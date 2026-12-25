use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};
use std::env;
use std::io;
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

use rustc_hash::FxHashMap;

use bam2tx::bam_util::{reg2bin, revcomp_packed_seq, reverse_qual, star_mapq, BamRecView};
use bam2tx::bgzf::{make_thread_pool, BgzfReader, BgzfWriter};
use bam2tx::gtf_index::{RawTxIndex, TxIndex};
use bam2tx::multi_table::MultiTable;
use bam2tx::spill::{BucketRec, SpillManager, TxBucket};

#[derive(Clone, Copy)]
struct Block {
    start: i32,
    end: i32,
}

#[derive(Clone, Copy)]
struct TxHit {
    tx_id: u32,
    tx_pos: i32,
    tx_rlen: i32,
}

struct CollapsedCigar {
    ops: [u32; 64],
    n: usize,
    overflow: Vec<u32>,
}

impl CollapsedCigar {
    fn new() -> Self {
        Self {
            ops: [0; 64],
            n: 0,
            overflow: Vec::new(),
        }
    }

    fn build(&mut self, rec: &BamRecView<'_>) {
        self.n = 0;
        self.overflow.clear();
        for c in rec.cigar_iter() {
            let op = c & 0xF;
            if op == 3 {
                continue; // strip N (intron)
            }
            let len = c >> 4;
            if !self.overflow.is_empty() {
                let last = self.overflow.last_mut().unwrap();
                if (*last & 0xF) == op {
                    *last = (((*last >> 4) + len) << 4) | op;
                } else {
                    self.overflow.push(c);
                }
            } else if self.n > 0 && (self.ops[self.n - 1] & 0xF) == op {
                self.ops[self.n - 1] = (((self.ops[self.n - 1] >> 4) + len) << 4) | op;
            } else if self.n < 64 {
                self.ops[self.n] = c;
                self.n += 1;
            } else {
                self.overflow.extend_from_slice(&self.ops);
                self.overflow.push(c);
            }
        }
    }

    #[inline]
    fn as_slice(&self) -> &[u32] {
        if self.overflow.is_empty() {
            &self.ops[..self.n]
        } else {
            &self.overflow
        }
    }
}

fn project_to_active(
    rec: &BamRecView<'_>,
    idx: &TxIndex,
    active_txs: &[u32],
    blocks: &mut Vec<Block>,
    hits: &mut Vec<TxHit>,
) {
    hits.clear();
    if rec.n_cigar_op == 0 || active_txs.is_empty() {
        return;
    }

    blocks.clear();
    blocks.push(Block {
        start: rec.pos,
        end: rec.pos,
    });
    for c in rec.cigar_iter() {
        let op = c & 0xF;
        let len = (c >> 4) as i32;
        if op == 0 || op == 2 || op == 7 || op == 8 {
            blocks.last_mut().unwrap().end += len;
        } else if op == 3 {
            let z = blocks.last().unwrap().end + len;
            blocks.push(Block { start: z, end: z });
        }
    }

    let nb = blocks.len();
    let b0_start = blocks[0].start;
    let b_last_end = blocks[nb - 1].end;
    let pe_rev = ((rec.flag & 0x1) != 0) && ((rec.flag & 0x10) != 0);

    for &tx_id in active_txs {
        let tx = &idx.txs[tx_id as usize];
        if b0_start < tx.min_start || b_last_end > tx.max_end {
            continue;
        }
        let ne = tx.n_exons as usize;
        if nb > ne {
            continue;
        }
        let ex_off = tx.exon_offset as usize;
        let ex = &idx.exons[ex_off..ex_off + ne];

        // Find largest k such that ex[k].start <= b0_start
        let k: usize = if ne <= 8 {
            let mut k = 0;
            while k + 1 < ne && ex[k + 1].start <= b0_start {
                k += 1;
            }
            k
        } else {
            let mut lo = 0usize;
            let mut hi = ne;
            while lo < hi {
                let mid = lo + ((hi - lo) >> 1);
                if ex[mid].start <= b0_start {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            if lo == 0 {
                continue;
            }
            lo - 1
        };

        if k + nb > ne || b0_start < ex[k].start {
            continue;
        }

        let mut ok = true;
        for i in 0..nb {
            let s = ex[k + i].start;
            let e = ex[k + i].end;
            let a = blocks[i].start;
            let b = blocks[i].end;
            if a < s || b > e || (i > 0 && a != s) || (i + 1 < nb && b != e) {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }

        // STAR quirk (pairs only): drop transcript if reverse mate starts on the last base of an exon
        if pe_rev && b0_start == ex[k].end - 1 {
            continue;
        }

        let off = &idx.cum_off[ex_off..ex_off + ne];
        let tx_start = off[k] + (b0_start - ex[k].start);
        let last_k = k + nb - 1;
        let tx_end = off[last_k] + (b_last_end - ex[last_k].start);
        let tx_rlen = tx_end - tx_start;
        let tx_pos = if tx.is_minus {
            tx.tx_len - tx_end
        } else {
            tx_start
        };

        hits.push(TxHit {
            tx_id,
            tx_pos,
            tx_rlen,
        });
    }
}

struct SweepLine<'a> {
    idx: &'a TxIndex,
    cur_chr: i32,
    next_tx: u32,
    end_tx: u32,
    active_txs: Vec<u32>,
}

impl<'a> SweepLine<'a> {
    fn new(idx: &'a TxIndex) -> Self {
        Self {
            idx,
            cur_chr: -1,
            next_tx: 0,
            end_tx: 0,
            active_txs: Vec::with_capacity(64),
        }
    }

    fn reset_chr(&mut self, gtid: i32) {
        self.cur_chr = gtid;
        self.active_txs.clear();
        if gtid >= 0 && (gtid as usize) < self.idx.chr_tx_begin.len() {
            self.next_tx = self.idx.chr_tx_begin[gtid as usize];
            self.end_tx = self.idx.chr_tx_end[gtid as usize];
        } else {
            self.next_tx = 0;
            self.end_tx = 0;
        }
    }

    fn advance_to(&mut self, gtid: i32, pos: i32) {
        if gtid != self.cur_chr {
            self.reset_chr(gtid);
        }
        // Order-preserving compaction keeps active_txs sorted by tx_id
        self.active_txs
            .retain(|&tid| self.idx.txs[tid as usize].max_end > pos);

        while self.next_tx < self.end_tx && self.idx.txs[self.next_tx as usize].min_start <= pos {
            if self.idx.txs[self.next_tx as usize].max_end > pos {
                self.active_txs.push(self.next_tx);
            }
            self.next_tx += 1;
        }
    }
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct MateKey {
    qname: Vec<u8>,
    hi: i32,
}

struct GenomeBamHeader {
    chrs: Vec<String>,
    rg_lines: Vec<String>,
}

fn read_genome_header(reader: &mut BgzfReader) -> io::Result<GenomeBamHeader> {
    let mut magic = [0u8; 4];
    if !reader.read_exact_or_eof(&mut magic)? || &magic != b"BAM\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Input is not a valid BAM file",
        ));
    }
    let mut b4 = [0u8; 4];
    reader.read_exact_or_eof(&mut b4)?;
    let l_text = i32::from_le_bytes(b4).max(0) as usize;
    let mut text = vec![0u8; l_text];
    if l_text > 0 {
        reader.read_exact_or_eof(&mut text)?;
    }

    let mut rg_lines = Vec::new();
    for line in text.split(|&b| b == b'\n') {
        if line.starts_with(b"@RG") {
            rg_lines.push(String::from_utf8_lossy(line).into_owned());
        }
    }

    reader.read_exact_or_eof(&mut b4)?;
    let n_ref = i32::from_le_bytes(b4).max(0) as usize;
    let mut chrs = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        reader.read_exact_or_eof(&mut b4)?;
        let l_name = i32::from_le_bytes(b4).max(0) as usize;
        let mut name = vec![0u8; l_name];
        reader.read_exact_or_eof(&mut name)?;
        if name.last() == Some(&0) {
            name.pop();
        }
        reader.read_exact_or_eof(&mut b4)?; // l_ref
        chrs.push(String::from_utf8_lossy(&name).into_owned());
    }

    Ok(GenomeBamHeader { chrs, rg_lines })
}

fn skip_genome_header(reader: &mut BgzfReader) -> io::Result<()> {
    let mut magic = [0u8; 4];
    reader.read_exact_or_eof(&mut magic)?;
    let mut b4 = [0u8; 4];
    reader.read_exact_or_eof(&mut b4)?;
    let l_text = i32::from_le_bytes(b4).max(0) as usize;
    if l_text > 0 {
        let mut tmp = vec![0u8; l_text];
        reader.read_exact_or_eof(&mut tmp)?;
    }
    reader.read_exact_or_eof(&mut b4)?;
    let n_ref = i32::from_le_bytes(b4).max(0) as usize;
    let mut tmp = Vec::new();
    for _ in 0..n_ref {
        reader.read_exact_or_eof(&mut b4)?;
        let l_name = i32::from_le_bytes(b4).max(0) as usize;
        tmp.resize(l_name + 4, 0);
        reader.read_exact_or_eof(&mut tmp)?;
    }
    Ok(())
}

fn write_tx_header(
    writer: &mut BgzfWriter,
    idx: &TxIndex,
    ghdr: &GenomeBamHeader,
) -> io::Result<()> {
    let mut text = Vec::with_capacity(idx.txs.len() * 34 + 512);
    text.extend_from_slice(b"@HD\tVN:1.6\tSO:coordinate\n");
    for tx in &idx.txs {
        text.extend_from_slice(b"@SQ\tSN:");
        text.extend_from_slice(idx.tx_name_bytes(tx));
        text.extend_from_slice(b"\tLN:");
        use std::io::Write;
        let _ = write!(&mut text, "{}\n", tx.tx_len);
    }
    for rg in &ghdr.rg_lines {
        text.extend_from_slice(rg.as_bytes());
        text.push(b'\n');
    }
    text.extend_from_slice(b"@PG\tID:bam2tx\tPN:bam2tx\tVN:1.0\n");

    writer.write_bytes(b"BAM\x01")?;
    writer.write_bytes(&(text.len() as i32).to_le_bytes())?;
    writer.write_bytes(&text)?;

    writer.write_bytes(&(idx.txs.len() as i32).to_le_bytes())?;
    for tx in &idx.txs {
        let name_nul = idx.tx_name_with_nul(tx);
        writer.write_bytes(&(name_nul.len() as i32).to_le_bytes())?;
        writer.write_bytes(name_nul)?;
        writer.write_bytes(&tx.tx_len.to_le_bytes())?;
    }
    writer.flush_block_boundary()?;
    writer.init_bai(idx.txs.len() as u32);
    Ok(())
}

// ============================================================================
// Pass 1: Count total transcript alignments (NH) for multi-mapping reads only
// ============================================================================
struct PendingMate1 {
    next_pos: i32,
    hits: Vec<TxHit>,
}

fn run_pass1_multimappers(reader: &mut BgzfReader, idx: &TxIndex) -> io::Result<MultiTable> {
    let mut multi_table = MultiTable::new();
    let mut pending: FxHashMap<MateKey, PendingMate1> = FxHashMap::default();
    let mut orphan_heap: BinaryHeap<Reverse<(i32, MateKey)>> = BinaryHeap::new();

    let mut sweep = SweepLine::new(idx);
    let mut raw_buf = Vec::with_capacity(4096);
    let mut blocks = Vec::with_capacity(32);
    let mut hits = Vec::with_capacity(64);
    let mut prev_chr = -1i32;

    while reader.read_bam_record(&mut raw_buf)? {
        let Some(rec) = BamRecView::parse_pass1(&raw_buf) else {
            continue;
        };
        if rec.tid < 0 || (rec.flag & 0x4) != 0 {
            continue;
        }
        // Fast path: NH == 1 in genome BAM means all transcript hits come from this single locus
        if rec.nh == 1 {
            continue;
        }

        if rec.tid != prev_chr {
            pending.clear();
            orphan_heap.clear();
            prev_chr = rec.tid;
        }

        // Evict orphan mates whose expected next_pos has already been passed
        while let Some(Reverse((np, _))) = orphan_heap.peek() {
            if rec.pos > *np {
                let Reverse((np, key)) = orphan_heap.pop().unwrap();
                if let Some(pm) = pending.get(&key) {
                    if pm.next_pos == np {
                        pending.remove(&key);
                    }
                }
            } else {
                break;
            }
        }

        let is_pe = (rec.flag & 0x1) != 0;
        if is_pe && ((rec.flag & 0x8) != 0 || rec.next_tid != rec.tid) {
            continue;
        }

        sweep.advance_to(rec.tid, rec.pos);
        project_to_active(&rec, idx, &sweep.active_txs, &mut blocks, &mut hits);

        if !is_pe {
            if !hits.is_empty() {
                multi_table.add_nh(rec.qname(), hits.len() as u32);
            }
        } else {
            let key = MateKey {
                qname: rec.qname().to_vec(),
                hi: rec.hi,
            };
            if let Some(pm) = pending.remove(&key) {
                let h1 = &pm.hits;
                let mut common = 0u32;
                let (mut i, mut j) = (0usize, 0usize);
                while i < h1.len() && j < hits.len() {
                    if h1[i].tx_id == hits[j].tx_id {
                        common += 1;
                        i += 1;
                        j += 1;
                    } else if h1[i].tx_id < hits[j].tx_id {
                        i += 1;
                    } else {
                        j += 1;
                    }
                }
                if common > 0 {
                    multi_table.add_nh(&key.qname, common);
                }
            } else if rec.pos <= rec.next_pos && !hits.is_empty() {
                orphan_heap.push(Reverse((rec.next_pos, key.clone())));
                pending.insert(
                    key,
                    PendingMate1 {
                        next_pos: rec.next_pos,
                        hits: hits.clone(),
                    },
                );
            }
        }
    }

    Ok(multi_table)
}

// ============================================================================
// Pass 2: Streaming Projection + Bounded-Memory Window Flush / Spill + BGZF/BAI
// ============================================================================
struct PendingMate2 {
    pos: i32,
    next_pos: i32,
    flag: u16,
    l_seq: i32,
    rg: Option<Vec<u8>>,
    cigar: Vec<u32>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    hits: Vec<TxHit>,
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn append_serialized_rec(
    bucket: &mut TxBucket,
    tid: i32,
    pos: i32,
    rlen: i32,
    next_tid: i32,
    next_pos: i32,
    tlen: i32,
    flag: u16,
    mapq: u8,
    nh: u32,
    hi: u32,
    qname_no_nul: &[u8],
    cigar: &[u32],
    l_seq: i32,
    seq: &[u8],
    qual: &[u8],
    rg: Option<&[u8]>,
) -> usize {
    let l_read_name = (qname_no_nul.len() + 1) as u8;
    let n_cigar = cigar.len() as u16;
    let seq_bytes = ((l_seq as usize) + 1) >> 1;
    let bin = reg2bin(pos, pos + rlen.max(1));

    let nh_sz: usize = if nh <= 255 {
        4
    } else if nh <= 65535 {
        5
    } else {
        7
    };
    let hi_sz: usize = if hi <= 255 {
        4
    } else if hi <= 65535 {
        5
    } else {
        7
    };
    let rg_sz: usize = match rg {
        Some(r) if !r.is_empty() => 3 + r.len() + 1,
        _ => 0,
    };
    let block_size = (32
        + l_read_name as usize
        + (n_cigar as usize) * 4
        + seq_bytes
        + l_seq as usize
        + nh_sz
        + hi_sz
        + rg_sz) as u32;
    let total_len = 4 + block_size as usize;

    let buf = &mut bucket.buf;
    let start_off = buf.len() as u32;
    buf.reserve(total_len);

    buf.extend_from_slice(&block_size.to_le_bytes());
    buf.extend_from_slice(&tid.to_le_bytes());
    buf.extend_from_slice(&pos.to_le_bytes());
    buf.push(l_read_name);
    buf.push(mapq);
    buf.extend_from_slice(&bin.to_le_bytes());
    buf.extend_from_slice(&n_cigar.to_le_bytes());
    buf.extend_from_slice(&flag.to_le_bytes());
    buf.extend_from_slice(&l_seq.to_le_bytes());
    buf.extend_from_slice(&next_tid.to_le_bytes());
    buf.extend_from_slice(&next_pos.to_le_bytes());
    buf.extend_from_slice(&tlen.to_le_bytes());

    buf.extend_from_slice(qname_no_nul);
    buf.push(0);

    for &c in cigar {
        buf.extend_from_slice(&c.to_le_bytes());
    }
    buf.extend_from_slice(seq);
    buf.extend_from_slice(qual);

    // NH tag
    buf.push(b'N');
    buf.push(b'H');
    if nh <= 255 {
        buf.push(b'C');
        buf.push(nh as u8);
    } else if nh <= 65535 {
        buf.push(b'S');
        buf.extend_from_slice(&(nh as u16).to_le_bytes());
    } else {
        buf.push(b'i');
        buf.extend_from_slice(&(nh as i32).to_le_bytes());
    }

    // HI tag
    buf.push(b'H');
    buf.push(b'I');
    if hi <= 255 {
        buf.push(b'C');
        buf.push(hi as u8);
    } else if hi <= 65535 {
        buf.push(b'S');
        buf.extend_from_slice(&(hi as u16).to_le_bytes());
    } else {
        buf.push(b'i');
        buf.extend_from_slice(&(hi as i32).to_le_bytes());
    }

    // Optional RG tag
    if let Some(r) = rg {
        if !r.is_empty() {
            buf.push(b'R');
            buf.push(b'G');
            buf.push(b'Z');
            buf.extend_from_slice(r);
            buf.push(0);
        }
    }

    bucket.recs.push(BucketRec {
        pos,
        rlen,
        off: start_off,
        len: total_len as u32,
        hi,
        flag,
        bin,
    });

    total_len + std::mem::size_of::<BucketRec>()
}

struct Pass2Stats {
    total_out_recs: u64,
    total_spills: u64,
    orphans_evicted: u64,
}

fn run_pass2_convert(
    reader: &mut BgzfReader,
    writer: &mut BgzfWriter,
    idx: &TxIndex,
    multi_table: &mut MultiTable,
    max_bucket_mem: usize,
    tmp_dir: PathBuf,
) -> io::Result<Pass2Stats> {
    let mut sweep = SweepLine::new(idx);
    let mut raw_buf = Vec::with_capacity(4096);
    let mut blocks = Vec::with_capacity(32);
    let mut hits = Vec::with_capacity(64);
    let mut ccig = CollapsedCigar::new();

    let mut rc_seq1 = Vec::new();
    let mut rq_qual1 = Vec::new();
    let mut rev_cig1 = Vec::new();
    let mut rc_seq2 = Vec::new();
    let mut rq_qual2 = Vec::new();
    let mut rev_cig2 = Vec::new();
    let mut common: Vec<(TxHit, TxHit)> = Vec::with_capacity(64);

    let mut pending: FxHashMap<MateKey, PendingMate2> = FxHashMap::default();
    let mut pending_pos_counts: BTreeMap<i32, u32> = BTreeMap::new();
    let mut orphan_heap: BinaryHeap<Reverse<(i32, MateKey)>> = BinaryHeap::new();

    let mut cur_chr = -1i32;
    let mut chr_tx_beg = 0u32;
    let mut chr_tx_cnt = 0usize;
    let mut flush_cursor = 0usize;
    let mut buckets: Vec<TxBucket> = Vec::new();
    let mut free_pool: Vec<TxBucket> = Vec::with_capacity(256);
    let mut bucket_mem_bytes: usize = 0;

    let mut spill_mgr = SpillManager::new(tmp_dir);
    let mut total_out_recs = 0u64;
    let mut orphans_evicted = 0u64;
    let mut rec_counter = 0u64;

    let dec_pending_pos = |map: &mut BTreeMap<i32, u32>, pos: i32| {
        if let Some(cnt) = map.get_mut(&pos) {
            *cnt -= 1;
            if *cnt == 0 {
                map.remove(&pos);
            }
        }
    };

    let flush_one_bucket = |local_idx: usize,
                            chr_tx_beg: u32,
                            buckets: &mut [TxBucket],
                            free_pool: &mut Vec<TxBucket>,
                            bucket_mem_bytes: &mut usize,
                            spill_mgr: &SpillManager,
                            writer: &mut BgzfWriter,
                            total_out_recs: &mut u64|
     -> io::Result<()> {
        let b = &mut buckets[local_idx];
        let mem_held = b.buf.len() + b.recs.len() * std::mem::size_of::<BucketRec>();
        *bucket_mem_bytes = bucket_mem_bytes.saturating_sub(mem_held);

        let tid = chr_tx_beg + local_idx as u32;
        if !spill_mgr.has_runs() {
            if b.recs.is_empty() {
                return Ok(());
            }
            b.sort_recs();
            let base = &b.buf;
            for r in &b.recs {
                let slice = &base[r.off as usize..r.off as usize + r.len as usize];
                writer.write_bam_record(
                    slice,
                    tid as i32,
                    r.pos,
                    r.pos + r.rlen.max(1),
                    r.bin,
                )?;
                *total_out_recs += 1;
            }
        } else {
            let written = spill_mgr.merge_and_write(tid, b, writer)?;
            *total_out_recs += written;
        }

        if free_pool.len() < 256 && b.buf.capacity() <= (1 << 20) && b.buf.capacity() > 0 {
            let mut recycled = std::mem::take(b);
            recycled.clear_keep_cap();
            free_pool.push(recycled);
        } else {
            *b = TxBucket::default();
        }
        Ok(())
    };

    while reader.read_bam_record(&mut raw_buf)? {
        let Some(rec) = BamRecView::parse(&raw_buf) else {
            continue;
        };
        if rec.tid < 0 || (rec.flag & 0x4) != 0 {
            continue;
        }

        if rec.tid != cur_chr {
            // Flush all remaining transcripts on previous chromosome
            pending.clear();
            pending_pos_counts.clear();
            orphan_heap.clear();
            while flush_cursor < chr_tx_cnt {
                flush_one_bucket(
                    flush_cursor,
                    chr_tx_beg,
                    &mut buckets,
                    &mut free_pool,
                    &mut bucket_mem_bytes,
                    &spill_mgr,
                    writer,
                    &mut total_out_recs,
                )?;
                flush_cursor += 1;
            }
            spill_mgr.clear_runs();
            buckets.clear();
            bucket_mem_bytes = 0;

            cur_chr = rec.tid;
            if cur_chr >= 0 && (cur_chr as usize) < idx.chr_tx_begin.len() {
                chr_tx_beg = idx.chr_tx_begin[cur_chr as usize];
                chr_tx_cnt = (idx.chr_tx_end[cur_chr as usize] - chr_tx_beg) as usize;
                buckets.resize_with(chr_tx_cnt, TxBucket::default);
            } else {
                chr_tx_beg = 0;
                chr_tx_cnt = 0;
            }
            flush_cursor = 0;
        }

        if chr_tx_cnt == 0 {
            continue;
        }

        // Evict orphan mates whose expected next_pos has already been passed
        while let Some(Reverse((np, _))) = orphan_heap.peek() {
            if rec.pos > *np {
                let Reverse((np, key)) = orphan_heap.pop().unwrap();
                if let Some(pm) = pending.get(&key) {
                    if pm.next_pos == np {
                        let pm_pos = pm.pos;
                        pending.remove(&key);
                        dec_pending_pos(&mut pending_pos_counts, pm_pos);
                        orphans_evicted += 1;
                    }
                }
            } else {
                break;
            }
        }

        let is_pe = (rec.flag & 0x1) != 0;
        if is_pe && ((rec.flag & 0x8) != 0 || rec.next_tid != rec.tid) {
            continue;
        }

        sweep.advance_to(rec.tid, rec.pos);
        project_to_active(&rec, idx, &sweep.active_txs, &mut blocks, &mut hits);

        if !is_pe {
            if !hits.is_empty() {
                let nh_tx: u32;
                let mut mi_next_hi: Option<u32> = None;
                if rec.nh == 1 {
                    nh_tx = hits.len() as u32;
                } else {
                    let Some(mi) = multi_table.get_mut(rec.qname()) else {
                        continue;
                    };
                    nh_tx = mi.total_nh;
                    mi_next_hi = Some(mi.next_hi);
                    mi.next_hi += hits.len() as u32;
                }
                let mq = star_mapq(nh_tx);
                ccig.build(&rec);
                let seq_bytes = ((rec.l_seq as usize) + 1) >> 1;
                let mut rc_ready = false;

                for (i, h) in hits.iter().enumerate() {
                    let tx = &idx.txs[h.tx_id as usize];
                    let (hi_tx, is_primary) = match mi_next_hi {
                        None => ((hits.len() - i) as u32, i == 0),
                        Some(base_hi) => {
                            let h_val = base_hi + i as u32;
                            (h_val, h_val == 1)
                        }
                    };

                    let mut fl = rec.flag & !0x400 & !0x100;
                    let (c_slice, s_slice, q_slice): (&[u32], &[u8], &[u8]) = if tx.is_minus {
                        fl ^= 0x10;
                        if !rc_ready {
                            rc_ready = true;
                            rc_seq1.resize(seq_bytes, 0);
                            rq_qual1.resize(rec.l_seq as usize, 0);
                            revcomp_packed_seq(rec.seq, &mut rc_seq1, rec.l_seq as usize);
                            reverse_qual(rec.qual, &mut rq_qual1);
                            rev_cig1.clear();
                            rev_cig1.extend(ccig.as_slice().iter().rev().copied());
                        }
                        (&rev_cig1, &rc_seq1, &rq_qual1)
                    } else {
                        (ccig.as_slice(), rec.seq, rec.qual)
                    };
                    if !is_primary {
                        fl |= 0x100;
                    }

                    let local_idx = (h.tx_id - chr_tx_beg) as usize;
                    let b = &mut buckets[local_idx];
                    if b.buf.capacity() == 0 {
                        if let Some(recycled) = free_pool.pop() {
                            *b = recycled;
                        }
                    }
                    bucket_mem_bytes += append_serialized_rec(
                        b,
                        h.tx_id as i32,
                        h.tx_pos,
                        h.tx_rlen,
                        -1,
                        -1,
                        0,
                        fl,
                        mq,
                        nh_tx,
                        hi_tx,
                        rec.qname(),
                        c_slice,
                        rec.l_seq,
                        s_slice,
                        q_slice,
                        rec.rg,
                    );
                }
            }
        } else {
            let key = MateKey {
                qname: rec.qname().to_vec(),
                hi: rec.hi,
            };
            if let Some(m1) = pending.remove(&key) {
                dec_pending_pos(&mut pending_pos_counts, m1.pos);
                common.clear();
                let (mut i, mut j) = (0usize, 0usize);
                while i < m1.hits.len() && j < hits.len() {
                    if m1.hits[i].tx_id == hits[j].tx_id {
                        common.push((m1.hits[i], hits[j]));
                        i += 1;
                        j += 1;
                    } else if m1.hits[i].tx_id < hits[j].tx_id {
                        i += 1;
                    } else {
                        j += 1;
                    }
                }

                if !common.is_empty() {
                    let mut nh_tx = 0u32;
                    let mut mi_next_hi: Option<u32> = None;
                    if rec.nh == 1 {
                        nh_tx = common.len() as u32;
                    } else if let Some(mi) = multi_table.get_mut(&key.qname) {
                        nh_tx = mi.total_nh;
                        mi_next_hi = Some(mi.next_hi);
                        mi.next_hi += common.len() as u32;
                    }

                    if nh_tx > 0 {
                        let mq = star_mapq(nh_tx);
                        ccig.build(&rec);
                        let seq1_bytes = ((m1.l_seq as usize) + 1) >> 1;
                        let seq2_bytes = ((rec.l_seq as usize) + 1) >> 1;
                        let mut rc_ready = false;

                        for (k, &(h1, h2)) in common.iter().enumerate() {
                            let tx = &idx.txs[h1.tx_id as usize];
                            let (hi_tx, is_primary) = match mi_next_hi {
                                None => ((common.len() - k) as u32, k == 0),
                                Some(base_hi) => {
                                    let h_val = base_hi + k as u32;
                                    (h_val, h_val == 1)
                                }
                            };

                            let mut f1 = m1.flag & !0x400 & !0x100;
                            let mut f2 = rec.flag & !0x400 & !0x100;
                            let (c1, s1, q1, c2, s2, q2): (
                                &[u32],
                                &[u8],
                                &[u8],
                                &[u32],
                                &[u8],
                                &[u8],
                            ) = if tx.is_minus {
                                f1 ^= 0x30;
                                f2 ^= 0x30;
                                if !rc_ready {
                                    rc_ready = true;
                                    rc_seq1.resize(seq1_bytes, 0);
                                    rq_qual1.resize(m1.l_seq as usize, 0);
                                    revcomp_packed_seq(&m1.seq, &mut rc_seq1, m1.l_seq as usize);
                                    reverse_qual(&m1.qual, &mut rq_qual1);
                                    rev_cig1.clear();
                                    rev_cig1.extend(m1.cigar.iter().rev().copied());

                                    rc_seq2.resize(seq2_bytes, 0);
                                    rq_qual2.resize(rec.l_seq as usize, 0);
                                    revcomp_packed_seq(rec.seq, &mut rc_seq2, rec.l_seq as usize);
                                    reverse_qual(rec.qual, &mut rq_qual2);
                                    rev_cig2.clear();
                                    rev_cig2.extend(ccig.as_slice().iter().rev().copied());
                                }
                                (&rev_cig1, &rc_seq1, &rq_qual1, &rev_cig2, &rc_seq2, &rq_qual2)
                            } else {
                                (
                                    &m1.cigar,
                                    &m1.seq,
                                    &m1.qual,
                                    ccig.as_slice(),
                                    rec.seq,
                                    rec.qual,
                                )
                            };

                            if !is_primary {
                                f1 |= 0x100;
                                f2 |= 0x100;
                            }

                            let r1 = (f1 & 0x10) != 0;
                            let r2 = (f2 & 0x10) != 0;
                            let (tl1, tl2) = if r1 != r2 {
                                let fwd_pos = if r1 { h2.tx_pos } else { h1.tx_pos };
                                let rev_end = if r1 {
                                    h1.tx_pos + h1.tx_rlen
                                } else {
                                    h2.tx_pos + h2.tx_rlen
                                };
                                let span = rev_end - fwd_pos;
                                (if r1 { -span } else { span }, if r2 { -span } else { span })
                            } else {
                                let left = h1.tx_pos.min(h2.tx_pos);
                                let right = (h1.tx_pos + h1.tx_rlen).max(h2.tx_pos + h2.tx_rlen);
                                let span = right - left;
                                let t1 = if h1.tx_pos <= h2.tx_pos { span } else { -span };
                                (t1, -t1)
                            };

                            let local_idx = (h1.tx_id - chr_tx_beg) as usize;
                            let b = &mut buckets[local_idx];
                            if b.buf.capacity() == 0 {
                                if let Some(recycled) = free_pool.pop() {
                                    *b = recycled;
                                }
                            }
                            let tx_tid = h1.tx_id as i32;
                            bucket_mem_bytes += append_serialized_rec(
                                b,
                                tx_tid,
                                h1.tx_pos,
                                h1.tx_rlen,
                                tx_tid,
                                h2.tx_pos,
                                tl1,
                                f1,
                                mq,
                                nh_tx,
                                hi_tx,
                                &key.qname,
                                c1,
                                m1.l_seq,
                                s1,
                                q1,
                                m1.rg.as_deref(),
                            );
                            bucket_mem_bytes += append_serialized_rec(
                                b,
                                tx_tid,
                                h2.tx_pos,
                                h2.tx_rlen,
                                tx_tid,
                                h1.tx_pos,
                                tl2,
                                f2,
                                mq,
                                nh_tx,
                                hi_tx,
                                &key.qname,
                                c2,
                                rec.l_seq,
                                s2,
                                q2,
                                rec.rg,
                            );
                        }
                    }
                }
            } else if rec.pos <= rec.next_pos && !hits.is_empty() {
                ccig.build(&rec);
                *pending_pos_counts.entry(rec.pos).or_insert(0) += 1;
                orphan_heap.push(Reverse((rec.next_pos, key.clone())));
                pending.insert(
                    key,
                    PendingMate2 {
                        pos: rec.pos,
                        next_pos: rec.next_pos,
                        flag: rec.flag,
                        l_seq: rec.l_seq,
                        rg: rec.rg.map(|r| r.to_vec()),
                        cigar: ccig.as_slice().to_vec(),
                        seq: rec.seq.to_vec(),
                        qual: rec.qual.to_vec(),
                        hits: hits.clone(),
                    },
                );
            }
        }

        // Periodically flush completed transcripts to keep memory small
        rec_counter += 1;
        if (rec_counter & 4095) == 0 {
            let mut safe_pos = rec.pos;
            if let Some((&min_pending_pos, _)) = pending_pos_counts.iter().next() {
                safe_pos = safe_pos.min(min_pending_pos);
            }
            while flush_cursor < chr_tx_cnt {
                let tid = chr_tx_beg + flush_cursor as u32;
                if idx.txs[tid as usize].max_end > safe_pos {
                    break;
                }
                flush_one_bucket(
                    flush_cursor,
                    chr_tx_beg,
                    &mut buckets,
                    &mut free_pool,
                    &mut bucket_mem_bytes,
                    &spill_mgr,
                    writer,
                    &mut total_out_recs,
                )?;
                flush_cursor += 1;
            }
        }

        // Enforce bounded memory: spill active buckets to disk if over budget
        if bucket_mem_bytes > max_bucket_mem {
            // First try flushing any completed transcripts before spilling!
            let mut safe_pos = rec.pos;
            if let Some((&min_pending_pos, _)) = pending_pos_counts.iter().next() {
                safe_pos = safe_pos.min(min_pending_pos);
            }
            while flush_cursor < chr_tx_cnt {
                let tid = chr_tx_beg + flush_cursor as u32;
                if idx.txs[tid as usize].max_end > safe_pos {
                    break;
                }
                flush_one_bucket(
                    flush_cursor,
                    chr_tx_beg,
                    &mut buckets,
                    &mut free_pool,
                    &mut bucket_mem_bytes,
                    &spill_mgr,
                    writer,
                    &mut total_out_recs,
                )?;
                flush_cursor += 1;
            }

            if bucket_mem_bytes > max_bucket_mem {
                spill_mgr.spill_buckets(&mut buckets, chr_tx_beg, flush_cursor)?;
                free_pool.clear();
                bucket_mem_bytes = 0;
            }
        }
    }

    // Final flush for last chromosome
    pending.clear();
    pending_pos_counts.clear();
    orphan_heap.clear();
    while flush_cursor < chr_tx_cnt {
        flush_one_bucket(
            flush_cursor,
            chr_tx_beg,
            &mut buckets,
            &mut free_pool,
            &mut bucket_mem_bytes,
            &spill_mgr,
            writer,
            &mut total_out_recs,
        )?;
        flush_cursor += 1;
    }
    spill_mgr.clear_runs();

    Ok(Pass2Stats {
        total_out_recs,
        total_spills: spill_mgr.total_spills,
        orphans_evicted,
    })
}

fn parse_mem_bytes(s: &str) -> Result<usize, String> {
    let trimmed = s.trim();
    if trimmed.is_empty() {
        return Err("Empty --max-mem value".to_string());
    }
    let upper = trimmed.to_ascii_uppercase();
    let (num_str, mult): (&str, usize) = if let Some(n) = upper.strip_suffix("GB") {
        (n, 1024 * 1024 * 1024)
    } else if let Some(n) = upper.strip_suffix('G') {
        (n, 1024 * 1024 * 1024)
    } else if let Some(n) = upper.strip_suffix("MB") {
        (n, 1024 * 1024)
    } else if let Some(n) = upper.strip_suffix('M') {
        (n, 1024 * 1024)
    } else if let Some(n) = upper.strip_suffix("KB") {
        (n, 1024)
    } else if let Some(n) = upper.strip_suffix('K') {
        (n, 1024)
    } else if let Some(n) = upper.strip_suffix('B') {
        (n, 1)
    } else {
        (upper.as_str(), 1)
    };
    let val: f64 = num_str
        .trim()
        .parse()
        .map_err(|_| format!("Invalid --max-mem value: {s}"))?;
    if !val.is_finite() || val <= 0.0 {
        return Err(format!("Invalid --max-mem value: {s}"));
    }
    Ok((val * mult as f64) as usize)
}

fn print_usage(prog: &str) {
    eprintln!(
        "Usage:\n  \
         Build index: {prog} --gtf <annotations.gtf[.gz]> --build-index <out.txidx>\n  \
         Convert BAM: {prog} (--gtf <annotations.gtf[.gz]> | --index <in.txidx>)\n               \
         --in <genomic.bam> --out <transcriptome.bam|->\n               \
         [--threads 4] [--level 1] [--uncompressed|-u] [--bai]\n               \
         [--max-mem 1G] [--tmp-dir <dir>] [--profile]"
    );
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    let prog = args.first().map(|s| s.as_str()).unwrap_or("bam2tx");

    let mut gtf_path: Option<String> = None;
    let mut idx_path: Option<String> = None;
    let mut build_idx_path: Option<String> = None;
    let mut in_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut tmp_dir: Option<PathBuf> = None;
    let mut threads: usize = 4;
    let mut level: i32 = 1;
    let mut write_bai = false;
    let mut profile = false;
    let mut max_mem_bytes: usize = 1024 * 1024 * 1024; // 1G default

    let mut i = 1;
    while i < args.len() {
        let arg = args[i].as_str();
        let next_val = |idx: &mut usize, name: &str| -> Result<String, String> {
            if *idx + 1 >= args.len() {
                return Err(format!("Missing value for {name}"));
            }
            *idx += 1;
            Ok(args[*idx].clone())
        };
        match arg {
            "--gtf" | "-g" => gtf_path = Some(next_val(&mut i, "--gtf")?),
            "--index" | "-x" => idx_path = Some(next_val(&mut i, "--index")?),
            "--build-index" => build_idx_path = Some(next_val(&mut i, "--build-index")?),
            "--in" | "-i" => in_path = Some(next_val(&mut i, "--in")?),
            "--out" | "-o" => out_path = Some(next_val(&mut i, "--out")?),
            "--threads" | "-t" => {
                threads = next_val(&mut i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "Invalid --threads")?
                    .max(1);
            }
            "--level" | "-l" => {
                level = next_val(&mut i, "--level")?
                    .parse::<i32>()
                    .map_err(|_| "Invalid --level")?;
            }
            "--uncompressed" | "-u" => level = 0,
            "--bai" => write_bai = true,
            "--max-mem" => max_mem_bytes = parse_mem_bytes(&next_val(&mut i, "--max-mem")?)?,
            "--tmp-dir" => tmp_dir = Some(PathBuf::from(next_val(&mut i, "--tmp-dir")?)),
            "--profile" => profile = true,
            "--help" | "-h" => {
                print_usage(prog);
                return Ok(());
            }
            _ => {
                eprintln!("Unknown argument: {arg}");
                print_usage(prog);
                process::exit(1);
            }
        }
        i += 1;
    }

    if let Some(build_out) = build_idx_path {
        let gtf = gtf_path.ok_or("--build-index requires --gtf")?;
        let raw = RawTxIndex::parse_gtf(Path::new(&gtf))?;
        raw.save(Path::new(&build_out))?;
        eprintln!(
            "Built index {} ({} transcripts, {} exons)",
            build_out,
            raw.txs.len(),
            raw.exons.len()
        );
        return Ok(());
    }

    let (in_path, out_path) = match (in_path, out_path) {
        (Some(inp), Some(outp)) if gtf_path.is_some() || idx_path.is_some() => (inp, outp),
        _ => {
            print_usage(prog);
            process::exit(1);
        }
    };

    let t0 = Instant::now();
    let raw = if let Some(ref ip) = idx_path {
        RawTxIndex::load(Path::new(ip))?
    } else {
        RawTxIndex::parse_gtf(Path::new(gtf_path.as_ref().unwrap()))?
    };
    let t1 = Instant::now();

    let pool = make_thread_pool(threads)?;
    let mut reader = BgzfReader::open(Path::new(&in_path), threads, pool.clone())?;
    let ghdr = read_genome_header(&mut reader)?;

    let tx_index = TxIndex::build_from_raw(raw, &ghdr.chrs);
    let t2 = Instant::now();

    // Pass 1: count multi-mappers
    let mut multi_table = run_pass1_multimappers(&mut reader, &tx_index)?;
    let t3 = Instant::now();

    // Pass 2: stream, project, coordinate-sort, write BGZF + optional BAI
    reader.rewind()?;
    skip_genome_header(&mut reader)?;

    let do_bai = write_bai && out_path != "-";
    let resolved_tmp_dir = tmp_dir.unwrap_or_else(|| {
        if out_path != "-" {
            Path::new(&out_path)
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .map(|p| p.to_path_buf())
                .unwrap_or_else(env::temp_dir)
        } else {
            env::temp_dir()
        }
    });
    // Reserve ~60% of --max-mem for active bucket buffers (min 1 MB)
    let max_bucket_mem = ((max_mem_bytes as f64) * 0.60).max(1024.0 * 1024.0) as usize;

    let mut writer = BgzfWriter::create(&out_path, level, threads, do_bai, pool)?;
    write_tx_header(&mut writer, &tx_index, &ghdr)?;
    let stats = run_pass2_convert(
        &mut reader,
        &mut writer,
        &tx_index,
        &mut multi_table,
        max_bucket_mem,
        resolved_tmp_dir,
    )?;
    writer.close()?;
    let t4 = Instant::now();

    if do_bai {
        let bai_path = format!("{out_path}.bai");
        writer.write_bai(Path::new(&bai_path))?;
    }
    let t5 = Instant::now();

    if profile {
        let ms = |a: Instant, b: Instant| b.duration_since(a).as_secs_f64() * 1000.0;
        eprintln!(
            "[profile] load_idx={:.1}ms build_tx_idx={:.1}ms pass1={:.1}ms (multi_reads={}) \
             pass2={:.1}ms (spills={}, orphans_evicted={}) bai_write={:.1}ms total={:.1}ms",
            ms(t0, t1),
            ms(t1, t2),
            ms(t2, t3),
            multi_table.len(),
            ms(t3, t4),
            stats.total_spills,
            stats.orphans_evicted,
            ms(t4, t5),
            ms(t0, t5)
        );
    }

    eprintln!(
        "Wrote {} transcriptome records ({} bytes)",
        stats.total_out_recs,
        writer.bytes_written()
    );
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("Error: {e}");
        process::exit(1);
    }
}
