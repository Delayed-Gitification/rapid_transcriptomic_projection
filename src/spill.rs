use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::PathBuf;

use rustc_hash::FxHashMap;

use crate::bgzf::BgzfWriter;

#[derive(Clone, Copy)]
pub struct BucketRec {
    pub pos: i32,
    pub rlen: i32,
    pub off: u32, // offset into TxBucket::buf
    pub len: u32, // total length including 4-byte block_size
    pub hi: u32,
    pub flag: u16,
    pub bin: u16,
}

#[derive(Default)]
pub struct TxBucket {
    pub buf: Vec<u8>,
    pub recs: Vec<BucketRec>,
}

impl TxBucket {
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    pub fn clear_keep_cap(&mut self) {
        self.buf.clear();
        self.recs.clear();
    }

    /// Sort records in-place by exact canonical key: `(pos, flag, hi, qname_bytes)`.
    pub fn sort_recs(&mut self) {
        if self.recs.len() <= 1 {
            return;
        }
        let base = &self.buf;
        self.recs.sort_unstable_by(|a, b| {
            a.pos
                .cmp(&b.pos)
                .then_with(|| a.flag.cmp(&b.flag))
                .then_with(|| a.hi.cmp(&b.hi))
                .then_with(|| {
                    let la = base[a.off as usize + 12] as usize;
                    let lb = base[b.off as usize + 12] as usize;
                    let qa = &base[a.off as usize + 36..a.off as usize + 36 + la];
                    let qb = &base[b.off as usize + 36..b.off as usize + 36 + lb];
                    qa.cmp(qb)
                })
        });
    }
}

struct SpillRun {
    path: PathBuf,
    /// Maps `tid` -> `(file_offset, n_recs)`
    index: FxHashMap<u32, (u64, u32)>,
}

pub struct SpillManager {
    tmp_dir: PathBuf,
    pid: u32,
    next_run_id: u64,
    runs: Vec<SpillRun>,
    pub total_spills: u64,
}

impl SpillManager {
    pub fn new(tmp_dir: PathBuf) -> Self {
        Self {
            tmp_dir,
            pid: std::process::id(),
            next_run_id: 0,
            runs: Vec::new(),
            total_spills: 0,
        }
    }

    #[inline]
    pub fn has_runs(&self) -> bool {
        !self.runs.is_empty()
    }

    /// Spill all non-empty buckets in `[flush_cursor..chr_tx_cnt)` to a sorted sequential run file,
    /// freeing their memory completely.
    pub fn spill_buckets(
        &mut self,
        buckets: &mut [TxBucket],
        chr_tx_beg: u32,
        flush_cursor: usize,
    ) -> io::Result<()> {
        let run_id = self.next_run_id;
        self.next_run_id += 1;
        let path = self
            .tmp_dir
            .join(format!("bam2tx_spill_{}_{}.tmp", self.pid, run_id));
        let file = File::create(&path)?;
        let mut w = BufWriter::with_capacity(1 << 20, file);
        let mut index = FxHashMap::default();
        let mut file_off = 0u64;

        for (offset, b) in buckets[flush_cursor..].iter_mut().enumerate() {
            if b.recs.is_empty() {
                continue;
            }
            b.sort_recs();
            let tid = chr_tx_beg + (flush_cursor + offset) as u32;
            index.insert(tid, (file_off, b.recs.len() as u32));

            let base = &b.buf;
            for r in &b.recs {
                // Compact 20-byte header + raw BAM record bytes
                let mut hdr = [0u8; 20];
                hdr[0..4].copy_from_slice(&r.pos.to_le_bytes());
                hdr[4..8].copy_from_slice(&r.rlen.to_le_bytes());
                hdr[8..12].copy_from_slice(&r.hi.to_le_bytes());
                hdr[12..14].copy_from_slice(&r.flag.to_le_bytes());
                hdr[14..16].copy_from_slice(&r.bin.to_le_bytes());
                hdr[16..20].copy_from_slice(&r.len.to_le_bytes());
                w.write_all(&hdr)?;
                let slice = &base[r.off as usize..r.off as usize + r.len as usize];
                w.write_all(slice)?;
                file_off += 20 + r.len as u64;
            }

            // Free memory completely
            b.buf = Vec::new();
            b.recs = Vec::new();
        }
        w.flush()?;

        if index.is_empty() {
            let _ = std::fs::remove_file(&path);
            return Ok(());
        }

        self.runs.push(SpillRun { path, index });
        self.total_spills += 1;
        Ok(())
    }

    /// Delete all spill run files for the completed chromosome.
    pub fn clear_runs(&mut self) {
        for run in self.runs.drain(..) {
            let _ = std::fs::remove_file(&run.path);
        }
    }

    /// Flush `tid` by k-way merging any spill runs containing `tid` with the in-memory `bucket`.
    /// Returns the number of records written.
    pub fn merge_and_write(
        &self,
        tid: u32,
        bucket: &mut TxBucket,
        writer: &mut BgzfWriter,
    ) -> io::Result<u64> {
        // Collect spill streams containing `tid`
        let mut disk_streams: Vec<DiskSpillStream> = Vec::new();
        for run in &self.runs {
            if let Some(&(off, n_recs)) = run.index.get(&tid) {
                disk_streams.push(DiskSpillStream::open(&run.path, off, n_recs)?);
            }
        }

        if disk_streams.is_empty() {
            // Fast path: no spill runs contain this tid
            if bucket.recs.is_empty() {
                return Ok(0);
            }
            bucket.sort_recs();
            let base = &bucket.buf;
            let mut count = 0u64;
            for r in &bucket.recs {
                let slice = &base[r.off as usize..r.off as usize + r.len as usize];
                writer.write_bam_record(
                    slice,
                    tid as i32,
                    r.pos,
                    r.pos + r.rlen.max(1),
                    r.bin,
                )?;
                count += 1;
            }
            return Ok(count);
        }

        // K-way merge of in-memory bucket (source 0) + disk_streams (sources 1..=k)
        bucket.sort_recs();
        let mut mem_idx = 0usize;
        let mut heap: BinaryHeap<Reverse<MergeItem>> = BinaryHeap::with_capacity(disk_streams.len() + 1);

        if mem_idx < bucket.recs.len() {
            heap.push(Reverse(MergeItem::from_mem(bucket, mem_idx)));
            mem_idx += 1;
        }
        for (i, stream) in disk_streams.iter_mut().enumerate() {
            if let Some(rec) = stream.next_rec()? {
                heap.push(Reverse(MergeItem {
                    source: i + 1,
                    rec,
                }));
            }
        }

        let mut count = 0u64;
        while let Some(Reverse(item)) = heap.pop() {
            let r = &item.rec;
            writer.write_bam_record(
                &r.raw,
                tid as i32,
                r.pos,
                r.pos + r.rlen.max(1),
                r.bin,
            )?;
            count += 1;

            if item.source == 0 {
                if mem_idx < bucket.recs.len() {
                    heap.push(Reverse(MergeItem::from_mem(bucket, mem_idx)));
                    mem_idx += 1;
                }
            } else {
                let sidx = item.source - 1;
                if let Some(next_rec) = disk_streams[sidx].next_rec()? {
                    heap.push(Reverse(MergeItem {
                        source: item.source,
                        rec: next_rec,
                    }));
                }
            }
        }

        Ok(count)
    }
}

impl Drop for SpillManager {
    fn drop(&mut self) {
        self.clear_runs();
    }
}

struct OwnedRec {
    pos: i32,
    rlen: i32,
    hi: u32,
    flag: u16,
    bin: u16,
    raw: Vec<u8>,
}

impl OwnedRec {
    #[inline]
    fn qname_with_nul(&self) -> &[u8] {
        let l = self.raw[12] as usize;
        &self.raw[36..36 + l]
    }
}

struct MergeItem {
    source: usize,
    rec: OwnedRec,
}

impl MergeItem {
    fn from_mem(bucket: &TxBucket, idx: usize) -> Self {
        let r = bucket.recs[idx];
        let raw = bucket.buf[r.off as usize..r.off as usize + r.len as usize].to_vec();
        Self {
            source: 0,
            rec: OwnedRec {
                pos: r.pos,
                rlen: r.rlen,
                hi: r.hi,
                flag: r.flag,
                bin: r.bin,
                raw,
            },
        }
    }
}

impl PartialEq for MergeItem {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for MergeItem {}

impl PartialOrd for MergeItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for MergeItem {
    fn cmp(&self, other: &Self) -> Ordering {
        self.rec
            .pos
            .cmp(&other.rec.pos)
            .then_with(|| self.rec.flag.cmp(&other.rec.flag))
            .then_with(|| self.rec.hi.cmp(&other.rec.hi))
            .then_with(|| self.rec.qname_with_nul().cmp(other.rec.qname_with_nul()))
            .then_with(|| self.source.cmp(&other.source))
    }
}

struct DiskSpillStream {
    reader: BufReader<File>,
    remaining: u32,
}

impl DiskSpillStream {
    fn open(path: &PathBuf, offset: u64, n_recs: u32) -> io::Result<Self> {
        let mut f = File::open(path)?;
        f.seek(SeekFrom::Start(offset))?;
        Ok(Self {
            reader: BufReader::with_capacity(64 * 1024, f),
            remaining: n_recs,
        })
    }

    fn next_rec(&mut self) -> io::Result<Option<OwnedRec>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        self.remaining -= 1;
        let mut hdr = [0u8; 20];
        self.reader.read_exact(&mut hdr)?;
        let pos = i32::from_le_bytes([hdr[0], hdr[1], hdr[2], hdr[3]]);
        let rlen = i32::from_le_bytes([hdr[4], hdr[5], hdr[6], hdr[7]]);
        let hi = u32::from_le_bytes([hdr[8], hdr[9], hdr[10], hdr[11]]);
        let flag = u16::from_le_bytes([hdr[12], hdr[13]]);
        let bin = u16::from_le_bytes([hdr[14], hdr[15]]);
        let len = u32::from_le_bytes([hdr[16], hdr[17], hdr[18], hdr[19]]) as usize;
        let mut raw = vec![0u8; len];
        self.reader.read_exact(&mut raw)?;
        Ok(Some(OwnedRec {
            pos,
            rlen,
            hi,
            flag,
            bin,
            raw,
        }))
    }
}
