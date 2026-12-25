use std::cell::RefCell;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::Arc;

use libdeflater::{CompressionLvl, Compressor, Crc, Decompressor};
use rayon::prelude::*;

pub const BGZF_MAX_BLOCK_SIZE: usize = 65536;
pub const BGZF_MAX_UNCOMP: usize = 65200; // guarantees even stored DEFLATE fits in 65536
pub const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

thread_local! {
    static TL_DECOMP: RefCell<Decompressor> = RefCell::new(Decompressor::new());
    static TL_COMP: RefCell<Option<(i32, Compressor)>> = const { RefCell::new(None) };
}

pub fn make_thread_pool(threads: usize) -> io::Result<Option<Arc<rayon::ThreadPool>>> {
    if threads <= 1 {
        return Ok(None);
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("ThreadPool error: {e}")))?;
    Ok(Some(Arc::new(pool)))
}

// ============================================================================
// Multi-threaded BGZF Reader (using libdeflater)
// ============================================================================
pub struct BgzfReader {
    reader: BufReader<File>,
    threads: usize,
    pool: Option<Arc<rayon::ThreadPool>>,
    batch_size: usize,
    n_valid: usize,
    cur_block: usize,
    cur_off: usize,
    eof: bool,
    raw_blocks: Vec<Vec<u8>>,
    out_blocks: Vec<Vec<u8>>,
}

impl BgzfReader {
    pub fn open(
        path: &Path,
        threads: usize,
        pool: Option<Arc<rayon::ThreadPool>>,
    ) -> io::Result<Self> {
        let file = File::open(path)?;
        let reader = BufReader::with_capacity(1 << 20, file);
        let threads = threads.max(1);
        let batch_size = if threads > 1 { threads * 8 } else { 1 };
        let mut raw_blocks = Vec::with_capacity(batch_size);
        let mut out_blocks = Vec::with_capacity(batch_size);
        for _ in 0..batch_size {
            raw_blocks.push(Vec::with_capacity(BGZF_MAX_BLOCK_SIZE));
            out_blocks.push(Vec::with_capacity(BGZF_MAX_BLOCK_SIZE));
        }
        Ok(Self {
            reader,
            threads,
            pool,
            batch_size,
            n_valid: 0,
            cur_block: 0,
            cur_off: 0,
            eof: false,
            raw_blocks,
            out_blocks,
        })
    }

    pub fn rewind(&mut self) -> io::Result<()> {
        self.reader.seek(SeekFrom::Start(0))?;
        self.n_valid = 0;
        self.cur_block = 0;
        self.cur_off = 0;
        self.eof = false;
        Ok(())
    }

    /// Read exactly `dst.len()` bytes; returns `Ok(false)` on clean EOF at boundary (0 bytes read).
    pub fn read_exact_or_eof(&mut self, dst: &mut [u8]) -> io::Result<bool> {
        let n = dst.len();
        let mut got = 0usize;
        while got < n {
            if self.cur_block >= self.n_valid || self.cur_off >= self.out_blocks[self.cur_block].len()
            {
                if !self.advance_block()? {
                    if got == 0 {
                        return Ok(false);
                    }
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "Truncated BGZF/BAM stream",
                    ));
                }
            }
            let blk = &self.out_blocks[self.cur_block];
            let avail = blk.len() - self.cur_off;
            let take = avail.min(n - got);
            dst[got..got + take].copy_from_slice(&blk[self.cur_off..self.cur_off + take]);
            self.cur_off += take;
            got += take;
        }
        Ok(true)
    }

    /// Read next BAM record body into `buf` (sets `buf.len() == block_size`). Returns `Ok(false)` at EOF.
    pub fn read_bam_record(&mut self, buf: &mut Vec<u8>) -> io::Result<bool> {
        let mut sz_bytes = [0u8; 4];
        if !self.read_exact_or_eof(&mut sz_bytes)? {
            return Ok(false);
        }
        let block_size = u32::from_le_bytes(sz_bytes) as usize;
        buf.resize(block_size, 0);
        if !self.read_exact_or_eof(buf)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "Truncated BAM record body",
            ));
        }
        Ok(true)
    }

    fn read_one_raw_block(&mut self, idx: usize) -> io::Result<bool> {
        let mut hdr = [0u8; 18];
        let mut got = 0usize;
        while got < 18 {
            let r = self.reader.read(&mut hdr[got..])?;
            if r == 0 {
                if got == 0 {
                    return Ok(false);
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "Truncated BGZF header",
                ));
            }
            got += r;
        }
        if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 8 || (hdr[3] & 4) == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Not a valid BGZF block",
            ));
        }
        let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
        let raw = &mut self.raw_blocks[idx];

        if xlen == 6 && hdr[12] == b'B' && hdr[13] == b'C' && hdr[14] == 2 && hdr[15] == 0 {
            let bsize = u16::from_le_bytes([hdr[16], hdr[17]]) as usize;
            let total = bsize + 1;
            if total < 26 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BGZF block too short",
                ));
            }
            raw.resize(total, 0);
            raw[..18].copy_from_slice(&hdr);
            self.reader.read_exact(&mut raw[18..total])?;
        } else {
            let mut extra = vec![0u8; xlen];
            let copy_len = xlen.min(6);
            extra[..copy_len].copy_from_slice(&hdr[12..12 + copy_len]);
            if xlen > 6 {
                self.reader.read_exact(&mut extra[6..xlen])?;
            }
            let mut bsize = None;
            let mut p = 0usize;
            while p + 4 <= xlen {
                let slen = u16::from_le_bytes([extra[p + 2], extra[p + 3]]) as usize;
                if extra[p] == b'B' && extra[p + 1] == b'C' && slen == 2 && p + 6 <= xlen {
                    bsize = Some(u16::from_le_bytes([extra[p + 4], extra[p + 5]]) as usize);
                    break;
                }
                p += 4 + slen;
            }
            let bsize = bsize.ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "Missing BGZF BC subfield")
            })?;
            let total = bsize + 1;
            let already = 12 + xlen;
            if total < already + 8 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "Invalid BGZF bsize",
                ));
            }
            raw.resize(total, 0);
            raw[..12].copy_from_slice(&hdr[..12]);
            raw[12..already].copy_from_slice(&extra);
            self.reader.read_exact(&mut raw[already..total])?;
        }
        Ok(true)
    }

    fn decompress_one(d: &mut Decompressor, raw: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
        if raw.len() < 26 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF block too short",
            ));
        }
        let n = raw.len();
        let isize = u32::from_le_bytes([raw[n - 4], raw[n - 3], raw[n - 2], raw[n - 1]]) as usize;
        if isize == 0 {
            out.clear();
            return Ok(());
        }
        out.resize(isize, 0);
        let actual = d.gzip_decompress(raw, out).map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("libdeflate BGZF decompression failed: {e:?}"),
            )
        })?;
        if actual != isize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF decompressed size mismatch",
            ));
        }
        Ok(())
    }

    fn advance_block(&mut self) -> io::Result<bool> {
        loop {
            if self.cur_block + 1 < self.n_valid {
                self.cur_block += 1;
                self.cur_off = 0;
                if !self.out_blocks[self.cur_block].is_empty() {
                    return Ok(true);
                }
                continue;
            }
            if self.eof {
                return Ok(false);
            }
            self.n_valid = 0;
            for i in 0..self.batch_size {
                if !self.read_one_raw_block(i)? {
                    self.eof = true;
                    break;
                }
                self.n_valid += 1;
            }
            if self.n_valid == 0 {
                return Ok(false);
            }

            let nv = self.n_valid;
            if self.threads == 1 || nv == 1 || self.pool.is_none() {
                TL_DECOMP.with(|cell| -> io::Result<()> {
                    let mut d = cell.borrow_mut();
                    for i in 0..nv {
                        Self::decompress_one(&mut d, &self.raw_blocks[i], &mut self.out_blocks[i])?;
                    }
                    Ok(())
                })?;
            } else {
                let pool = self.pool.as_ref().unwrap();
                let raw_slice = &self.raw_blocks[..nv];
                let out_slice = &mut self.out_blocks[..nv];
                pool.install(|| {
                    raw_slice
                        .par_iter()
                        .zip(out_slice.par_iter_mut())
                        .try_for_each(|(raw, out)| {
                            TL_DECOMP.with(|cell| {
                                let mut d = cell.borrow_mut();
                                Self::decompress_one(&mut d, raw, out)
                            })
                        })
                })?;
            }

            self.cur_block = 0;
            self.cur_off = 0;
            if !self.out_blocks[0].is_empty() {
                return Ok(true);
            }
        }
    }
}

// ============================================================================
// On-the-fly BAI Index Builder
// ============================================================================
#[derive(Clone, Copy)]
enum BaiEvent {
    Complete {
        tid: i32,
        beg: i32,
        end: i32,
        bin: u16,
        uoff_beg: u16,
        uoff_end: u16,
    },
    SpanStart {
        tid: i32,
        beg: i32,
        end: i32,
        bin: u16,
        uoff_beg: u16,
    },
    SpanEnd {
        uoff_end: u16,
    },
}

#[derive(Default)]
struct RefIdx {
    has_data: bool,
    ref_beg: u64,
    ref_end: u64,
    n_mapped: u64,
    bins: Vec<(u16, Vec<(u64, u64)>)>,
    ioffsets: Vec<u64>,
}

pub struct BaiBuilder {
    n_ref: u32,
    refs: Vec<RefIdx>,
}

impl BaiBuilder {
    pub fn new() -> Self {
        Self {
            n_ref: 0,
            refs: Vec::new(),
        }
    }

    pub fn init(&mut self, n_ref: u32) {
        self.n_ref = n_ref;
        self.refs.clear();
        self.refs.resize_with(n_ref as usize, RefIdx::default);
    }

    pub fn add_record(
        &mut self,
        tid: i32,
        beg: i32,
        end: i32,
        bin: u16,
        voff_beg: u64,
        voff_end: u64,
    ) {
        if tid < 0 || (tid as u32) >= self.n_ref {
            return;
        }
        let r = &mut self.refs[tid as usize];
        if !r.has_data {
            r.has_data = true;
            r.ref_beg = voff_beg;
        }
        r.ref_end = voff_end;
        r.n_mapped += 1;

        // Bin chunks (small flat vector of (bin, chunks) - almost always 1 bin per transcript)
        let chunks = if let Some(pos) = r.bins.iter().position(|kv| kv.0 == bin) {
            &mut r.bins[pos].1
        } else {
            r.bins.push((bin, Vec::new()));
            &mut r.bins.last_mut().unwrap().1
        };

        if let Some(last) = chunks.last_mut() {
            if (last.1 >> 16) == (voff_beg >> 16) || last.1 == voff_beg {
                last.1 = voff_end;
            } else {
                chunks.push((voff_beg, voff_end));
            }
        } else {
            chunks.push((voff_beg, voff_end));
        }

        // Linear index (16kb windows)
        let win_beg = (beg >> 14).max(0) as usize;
        let win_end = ((if end > beg { end - 1 } else { beg }) >> 14).max(0) as usize;
        if win_end + 1 > r.ioffsets.len() {
            r.ioffsets.resize(win_end + 1, 0);
        }
        for w in win_beg..=win_end {
            if r.ioffsets[w] == 0 {
                r.ioffsets[w] = voff_beg;
            }
        }
    }

    pub fn write(&self, path: &Path) -> io::Result<()> {
        let f = File::create(path)?;
        let mut w = BufWriter::with_capacity(1 << 20, f);

        w.write_all(b"BAI\x01")?;
        w.write_all(&self.n_ref.to_le_bytes())?;

        for tid in 0..(self.n_ref as usize) {
            let r = &self.refs[tid];
            if !r.has_data {
                w.write_all(&0u32.to_le_bytes())?; // n_bin
                w.write_all(&0u32.to_le_bytes())?; // n_intv
            } else {
                // Sort bins deterministically by bin_id
                let mut sorted_bins = r.bins.clone();
                sorted_bins.sort_unstable_by_key(|kv| kv.0);

                // n_bin includes pseudo-bin 37450
                let n_bin = (sorted_bins.len() + 1) as u32;
                w.write_all(&n_bin.to_le_bytes())?;
                for (bin_id, chunks) in &sorted_bins {
                    w.write_all(&(*bin_id as u32).to_le_bytes())?;
                    w.write_all(&(chunks.len() as u32).to_le_bytes())?;
                    for &(cbeg, cend) in chunks {
                        w.write_all(&cbeg.to_le_bytes())?;
                        w.write_all(&cend.to_le_bytes())?;
                    }
                }
                // Pseudo-bin 37450
                w.write_all(&37450u32.to_le_bytes())?;
                w.write_all(&2u32.to_le_bytes())?;
                w.write_all(&r.ref_beg.to_le_bytes())?;
                w.write_all(&r.ref_end.to_le_bytes())?;
                w.write_all(&r.n_mapped.to_le_bytes())?;
                w.write_all(&0u64.to_le_bytes())?; // n_unmapped

                // Linear index: fill gaps with previous non-zero offset (per SAM/BAI spec)
                w.write_all(&(r.ioffsets.len() as u32).to_le_bytes())?;
                let mut last = 0u64;
                for &off in &r.ioffsets {
                    if off != 0 {
                        last = off;
                    }
                    w.write_all(&last.to_le_bytes())?;
                }
            }
        }
        w.write_all(&0u64.to_le_bytes())?; // n_no_coor
        w.flush()
    }
}

// ============================================================================
// Multi-threaded BGZF Writer (using libdeflater) with optional on-the-fly BAI
// ============================================================================
struct PendingBai {
    tid: i32,
    beg: i32,
    end: i32,
    bin: u16,
    voff_beg: u64,
}

pub struct BgzfWriter {
    sink: BufWriter<Box<dyn Write>>,
    level: i32,
    threads: usize,
    pool: Option<Arc<rayon::ThreadPool>>,
    build_bai: bool,
    closed: bool,
    batch_size: usize,
    cur_idx: usize,
    block_seq: u64,
    total_written: u64,
    in_blocks: Vec<Vec<u8>>,
    out_blocks: Vec<Vec<u8>>,
    bai_events: Vec<Vec<BaiEvent>>,
    bai: BaiBuilder,
    pending_bai: Option<PendingBai>,
}

impl BgzfWriter {
    pub fn create(
        path: &str,
        level: i32,
        threads: usize,
        build_bai: bool,
        pool: Option<Arc<rayon::ThreadPool>>,
    ) -> io::Result<Self> {
        let level = level.clamp(0, 12);
        let threads = threads.max(1);
        let sink: Box<dyn Write> = if path == "-" {
            Box::new(io::stdout())
        } else {
            Box::new(File::create(path)?)
        };
        let sink = BufWriter::with_capacity(1 << 20, sink);
        let batch_size = if threads > 1 { threads * 8 } else { 1 };
        let mut in_blocks = Vec::with_capacity(batch_size);
        let mut out_blocks = Vec::with_capacity(batch_size);
        let mut bai_events = Vec::with_capacity(batch_size);
        for _ in 0..batch_size {
            in_blocks.push(Vec::with_capacity(BGZF_MAX_UNCOMP));
            out_blocks.push(Vec::with_capacity(BGZF_MAX_BLOCK_SIZE));
            bai_events.push(Vec::new());
        }
        Ok(Self {
            sink,
            level,
            threads,
            pool,
            build_bai,
            closed: false,
            batch_size,
            cur_idx: 0,
            block_seq: 0,
            total_written: 0,
            in_blocks,
            out_blocks,
            bai_events,
            bai: BaiBuilder::new(),
            pending_bai: None,
        })
    }

    pub fn init_bai(&mut self, n_ref: u32) {
        if self.build_bai {
            self.bai.init(n_ref);
        }
    }

    pub fn write_bytes(&mut self, data: &[u8]) -> io::Result<()> {
        let mut pos = 0usize;
        let n = data.len();
        while pos < n {
            let space = BGZF_MAX_UNCOMP - self.in_blocks[self.cur_idx].len();
            if space == 0 {
                self.next_block()?;
                continue;
            }
            let take = space.min(n - pos);
            self.in_blocks[self.cur_idx].extend_from_slice(&data[pos..pos + take]);
            pos += take;
        }
        Ok(())
    }

    /// Write a single BAM record (including its 4-byte `block_size` prefix) and record BAI metadata.
    /// Completely immune to batch boundaries across any thread count.
    pub fn write_bam_record(
        &mut self,
        rec_with_len: &[u8],
        tid: i32,
        beg: i32,
        end: i32,
        bin: u16,
    ) -> io::Result<()> {
        if !self.build_bai {
            return self.write_bytes(rec_with_len);
        }
        if self.in_blocks[self.cur_idx].len() == BGZF_MAX_UNCOMP {
            self.next_block()?;
        }
        let start_seq = self.block_seq;
        let cur_len = self.in_blocks[self.cur_idx].len();
        let uoff_beg = cur_len as u16;
        let total_len = rec_with_len.len();

        if cur_len + total_len <= BGZF_MAX_UNCOMP {
            self.in_blocks[self.cur_idx].extend_from_slice(rec_with_len);
            let uoff_end = self.in_blocks[self.cur_idx].len() as u16;
            self.bai_events[self.cur_idx].push(BaiEvent::Complete {
                tid,
                beg,
                end,
                bin,
                uoff_beg,
                uoff_end,
            });
        } else {
            // Emit SpanStart BEFORE writing bytes so even if next_block() flushes this batch
            // mid-record, the start block's coff is captured in pending_bai.
            self.bai_events[self.cur_idx].push(BaiEvent::SpanStart {
                tid,
                beg,
                end,
                bin,
                uoff_beg,
            });
            self.write_bytes(rec_with_len)?;
            debug_assert!(self.block_seq > start_seq);
            let uoff_end = self.in_blocks[self.cur_idx].len() as u16;
            self.bai_events[self.cur_idx].push(BaiEvent::SpanEnd { uoff_end });
        }
        Ok(())
    }

    /// Force a BGZF block boundary (e.g. immediately after the BAM header).
    pub fn flush_block_boundary(&mut self) -> io::Result<()> {
        if !self.in_blocks[self.cur_idx].is_empty() {
            self.next_block()?;
        }
        Ok(())
    }

    pub fn write_bai(&self, bai_path: &Path) -> io::Result<()> {
        if self.build_bai {
            self.bai.write(bai_path)?;
        }
        Ok(())
    }

    pub fn close(&mut self) -> io::Result<()> {
        if self.closed {
            return Ok(());
        }
        self.closed = true;
        if !self.in_blocks[self.cur_idx].is_empty() {
            self.cur_idx += 1;
            self.block_seq += 1;
        }
        if self.cur_idx > 0 {
            let nb = self.cur_idx;
            self.flush_batch(nb)?;
            self.cur_idx = 0;
        }
        self.sink.write_all(&BGZF_EOF_BLOCK)?;
        self.total_written += BGZF_EOF_BLOCK.len() as u64;
        self.sink.flush()
    }

    pub fn bytes_written(&self) -> u64 {
        self.total_written
    }

    fn next_block(&mut self) -> io::Result<()> {
        self.cur_idx += 1;
        self.block_seq += 1;
        if self.cur_idx == self.batch_size {
            let nb = self.batch_size;
            self.flush_batch(nb)?;
            self.cur_idx = 0;
        }
        Ok(())
    }

    fn compress_one(level: i32, input: &[u8], out: &mut Vec<u8>) {
        let ulen = input.len() as u32;
        let mut crc_calc = Crc::new();
        crc_calc.update(input);
        let crc = crc_calc.sum();

        out.resize(BGZF_MAX_BLOCK_SIZE, 0);

        let csize: usize = if level > 0 {
            TL_COMP.with(|cell| {
                let mut guard = cell.borrow_mut();
                let need_init = match guard.as_ref() {
                    Some((lvl, _)) => *lvl != level,
                    None => true,
                };
                if need_init {
                    let clvl = CompressionLvl::new(level).expect("invalid compression level");
                    *guard = Some((level, Compressor::new(clvl)));
                }
                let (_, comp) = guard.as_mut().unwrap();
                comp.deflate_compress(input, &mut out[18..BGZF_MAX_BLOCK_SIZE - 8])
                    .unwrap_or(0)
            })
        } else {
            0
        };

        let csize = if csize == 0 {
            // Uncompressed stored DEFLATE block (level 0 or incompressible fallback)
            out[18] = 0x01;
            let len16 = ulen as u16;
            let nlen16 = !len16;
            out[19..21].copy_from_slice(&len16.to_le_bytes());
            out[21..23].copy_from_slice(&nlen16.to_le_bytes());
            out[23..23 + input.len()].copy_from_slice(input);
            5 + input.len()
        } else {
            csize
        };

        let total = 18 + csize + 8;
        out.truncate(total);

        // 18-byte BGZF header
        out[0] = 0x1f;
        out[1] = 0x8b;
        out[2] = 0x08;
        out[3] = 0x04;
        out[4] = 0;
        out[5] = 0;
        out[6] = 0;
        out[7] = 0;
        out[8] = 0;
        out[9] = 0xff;
        out[10] = 6;
        out[11] = 0; // XLEN = 6
        out[12] = b'B';
        out[13] = b'C';
        out[14] = 2;
        out[15] = 0; // SLEN = 2
        let bsize = (total - 1) as u16;
        out[16..18].copy_from_slice(&bsize.to_le_bytes());

        // 8-byte trailer
        out[18 + csize..18 + csize + 4].copy_from_slice(&crc.to_le_bytes());
        out[18 + csize + 4..18 + csize + 8].copy_from_slice(&ulen.to_le_bytes());
    }

    fn flush_batch(&mut self, n_blocks: usize) -> io::Result<()> {
        let level = self.level;
        if self.threads == 1 || n_blocks == 1 || level == 0 || self.pool.is_none() {
            for i in 0..n_blocks {
                Self::compress_one(level, &self.in_blocks[i], &mut self.out_blocks[i]);
            }
        } else {
            let pool = self.pool.as_ref().unwrap();
            let in_slice = &self.in_blocks[..n_blocks];
            let out_slice = &mut self.out_blocks[..n_blocks];
            pool.install(|| {
                in_slice
                    .par_iter()
                    .zip(out_slice.par_iter_mut())
                    .for_each(|(inp, out)| {
                        Self::compress_one(level, inp, out);
                    });
            });
        }

        for i in 0..n_blocks {
            let coff = self.total_written;
            let out = &self.out_blocks[i];
            self.sink.write_all(out)?;
            self.total_written += out.len() as u64;

            if self.build_bai {
                for ev in &self.bai_events[i] {
                    match *ev {
                        BaiEvent::Complete {
                            tid,
                            beg,
                            end,
                            bin,
                            uoff_beg,
                            uoff_end,
                        } => {
                            let voff_beg = (coff << 16) | (uoff_beg as u64);
                            let voff_end = (coff << 16) | (uoff_end as u64);
                            self.bai.add_record(tid, beg, end, bin, voff_beg, voff_end);
                        }
                        BaiEvent::SpanStart {
                            tid,
                            beg,
                            end,
                            bin,
                            uoff_beg,
                        } => {
                            self.pending_bai = Some(PendingBai {
                                tid,
                                beg,
                                end,
                                bin,
                                voff_beg: (coff << 16) | (uoff_beg as u64),
                            });
                        }
                        BaiEvent::SpanEnd { uoff_end } => {
                            if let Some(p) = self.pending_bai.take() {
                                let voff_end = (coff << 16) | (uoff_end as u64);
                                self.bai
                                    .add_record(p.tid, p.beg, p.end, p.bin, p.voff_beg, voff_end);
                            }
                        }
                    }
                }
                self.bai_events[i].clear();
            }
            self.in_blocks[i].clear();
        }
        Ok(())
    }
}

impl Drop for BgzfWriter {
    fn drop(&mut self) {
        let _ = self.close();
    }
}
