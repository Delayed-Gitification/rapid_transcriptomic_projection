use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use memchr::memchr;
use rustc_hash::FxHashMap;

#[derive(Clone, Copy, Debug)]
pub struct Exon {
    pub start: i32, // 0-based inclusive
    pub end: i32,   // 0-based exclusive
}

#[derive(Clone, Copy, Debug)]
pub struct Transcript {
    pub tx_id: u32,       // final BAM tid (0 .. n_tx-1)
    pub gtf_idx: u32,     // original appearance order in GTF
    pub genome_tid: i32,  // BAM tid in genome BAM (-1 if chr not in genome BAM)
    pub min_start: i32,   // 0-based min exon start
    pub max_end: i32,     // 0-based max exon end
    pub tx_len: i32,      // sum of exon lengths
    pub exon_offset: u32, // index into flat exons[] array
    pub n_exons: u32,
    pub name_offset: u32, // index into flat tx_name_pool[]
    pub name_len: u16,
    pub is_minus: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct RawTx {
    pub chr_id: u32,
    pub gtf_idx: u32,
    pub min_start: i32,
    pub max_end: i32,
    pub tx_len: i32,
    pub exon_offset: u32,
    pub n_exons: u32,
    pub name_offset: u32,
    pub name_len: u16,
    pub is_minus: u8,
}

pub struct RawTxIndex {
    pub chr_names: Vec<String>,
    pub tx_name_pool: Vec<u8>, // null-terminated entries
    pub exons: Vec<Exon>,
    pub cum_off: Vec<i32>,
    pub txs: Vec<RawTx>,
}

const MAGIC: u32 = 0x58444954; // "TIDX"
const VERSION: u32 = 1;

fn parse_i32_ascii(bytes: &[u8]) -> i32 {
    let mut val: i32 = 0;
    let mut neg = false;
    let mut i = 0;
    if i < bytes.len() && bytes[i] == b'-' {
        neg = true;
        i += 1;
    }
    while i < bytes.len() {
        let b = bytes[i];
        if b.is_ascii_digit() {
            val = val.wrapping_mul(10).wrapping_add((b - b'0') as i32);
            i += 1;
        } else {
            break;
        }
    }
    if neg { -val } else { val }
}

fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || needle.len() > haystack.len() {
        return None;
    }
    let first = needle[0];
    let mut pos = 0;
    while pos + needle.len() <= haystack.len() {
        let rel = memchr(first, &haystack[pos..haystack.len() - needle.len() + 1])?;
        let idx = pos + rel;
        if &haystack[idx..idx + needle.len()] == needle {
            return Some(idx);
        }
        pos = idx + 1;
    }
    None
}

impl RawTxIndex {
    pub fn parse_gtf(gtf_path: &Path) -> io::Result<Self> {
        let mut f = File::open(gtf_path)?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        let is_gz = n == 2 && magic[0] == 0x1f && magic[1] == 0x8b;
        drop(f);

        let file = File::open(gtf_path)?;
        let mut reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(file)))
        } else {
            Box::new(BufReader::with_capacity(1 << 20, file))
        };

        struct TempTx {
            chr_id: u32,
            gtf_idx: u32,
            is_minus: u8,
            name: Vec<u8>,
            exons: Vec<Exon>,
        }

        let mut chr_names: Vec<String> = Vec::new();
        let mut chr_map: FxHashMap<Vec<u8>, u32> = FxHashMap::default();
        let mut temp_txs: Vec<TempTx> = Vec::with_capacity(260_000);
        let mut tx_map: FxHashMap<Vec<u8>, u32> =
            FxHashMap::with_capacity_and_hasher(300_000, Default::default());

        let mut line = Vec::with_capacity(1024);
        loop {
            line.clear();
            let bytes_read = reader.read_until(b'\n', &mut line)?;
            if bytes_read == 0 {
                break;
            }
            if line.is_empty() || line[0] == b'#' {
                continue;
            }

            // Tab-delimited: col0=chr, col2=feature, col3=start, col4=end, col6=strand, col8=attrs
            let Some(t0) = memchr(b'\t', &line) else { continue };
            let chr_bytes = &line[..t0];

            let Some(rel1) = memchr(b'\t', &line[t0 + 1..]) else { continue };
            let t1 = t0 + 1 + rel1;
            let Some(rel2) = memchr(b'\t', &line[t1 + 1..]) else { continue };
            let t2 = t1 + 1 + rel2;

            // Feature must be "exon"
            if &line[t1 + 1..t2] != b"exon" {
                continue;
            }

            let Some(rel3) = memchr(b'\t', &line[t2 + 1..]) else { continue };
            let t3 = t2 + 1 + rel3;
            let Some(rel4) = memchr(b'\t', &line[t3 + 1..]) else { continue };
            let t4 = t3 + 1 + rel4;
            let Some(rel5) = memchr(b'\t', &line[t4 + 1..]) else { continue };
            let t5 = t4 + 1 + rel5;
            let Some(rel6) = memchr(b'\t', &line[t5 + 1..]) else { continue };
            let t6 = t5 + 1 + rel6;
            let Some(rel7) = memchr(b'\t', &line[t6 + 1..]) else { continue };
            let t7 = t6 + 1 + rel7;

            let s = parse_i32_ascii(&line[t2 + 1..t3]) - 1; // 0-based inclusive
            let e = parse_i32_ascii(&line[t3 + 1..t4]); // 0-based exclusive
            let is_minus = if line[t5 + 1] == b'-' { 1u8 } else { 0u8 };

            let attr = &line[t7 + 1..];
            let Some(kpos) = find_subslice(attr, b"transcript_id \"") else {
                continue;
            };
            let id_start = kpos + 15;
            let Some(id_rel_end) = memchr(b'"', &attr[id_start..]) else {
                continue;
            };
            let tx_name = &attr[id_start..id_start + id_rel_end];

            if let Some(&idx) = tx_map.get(tx_name) {
                temp_txs[idx as usize].exons.push(Exon { start: s, end: e });
            } else {
                let cid = if let Some(&c) = chr_map.get(chr_bytes) {
                    c
                } else {
                    let c = chr_names.len() as u32;
                    chr_names.push(String::from_utf8_lossy(chr_bytes).into_owned());
                    chr_map.insert(chr_bytes.to_vec(), c);
                    c
                };
                let idx = temp_txs.len() as u32;
                let tx_vec = tx_name.to_vec();
                tx_map.insert(tx_vec.clone(), idx);
                temp_txs.push(TempTx {
                    chr_id: cid,
                    gtf_idx: idx,
                    is_minus,
                    name: tx_vec,
                    exons: vec![Exon { start: s, end: e }],
                });
            }
        }

        let mut txs = Vec::with_capacity(temp_txs.len());
        let mut exons = Vec::with_capacity(temp_txs.len() * 6);
        let mut cum_off = Vec::with_capacity(temp_txs.len() * 6);
        let mut tx_name_pool = Vec::with_capacity(temp_txs.len() * 20);

        for mut tt in temp_txs {
            tt.exons.sort_unstable_by_key(|ex| ex.start);
            let min_start = tt.exons.first().unwrap().start;
            let max_end = tt.exons.last().unwrap().end;
            let exon_offset = exons.len() as u32;
            let n_exons = tt.exons.len() as u32;
            let name_offset = tx_name_pool.len() as u32;
            let name_len = tt.name.len() as u16;

            let mut acc = 0i32;
            for ex in tt.exons {
                exons.push(ex);
                cum_off.push(acc);
                acc += ex.end - ex.start;
            }
            tx_name_pool.extend_from_slice(&tt.name);
            tx_name_pool.push(0);

            txs.push(RawTx {
                chr_id: tt.chr_id,
                gtf_idx: tt.gtf_idx,
                min_start,
                max_end,
                tx_len: acc,
                exon_offset,
                n_exons,
                name_offset,
                name_len,
                is_minus: tt.is_minus,
            });
        }

        Ok(Self {
            chr_names,
            tx_name_pool,
            exons,
            cum_off,
            txs,
        })
    }

    pub fn save(&self, path: &Path) -> io::Result<()> {
        let f = File::create(path)?;
        let mut w = BufWriter::with_capacity(1 << 20, f);

        let hdr: [u32; 6] = [
            MAGIC,
            VERSION,
            self.chr_names.len() as u32,
            self.txs.len() as u32,
            self.exons.len() as u32,
            self.tx_name_pool.len() as u32,
        ];
        for v in hdr {
            w.write_all(&v.to_le_bytes())?;
        }
        for c in &self.chr_names {
            let b = c.as_bytes();
            w.write_all(&(b.len() as u32).to_le_bytes())?;
            w.write_all(b)?;
        }
        // RawTx: 36 bytes each (matches C++ layout)
        for rt in &self.txs {
            w.write_all(&rt.chr_id.to_le_bytes())?;
            w.write_all(&rt.gtf_idx.to_le_bytes())?;
            w.write_all(&rt.min_start.to_le_bytes())?;
            w.write_all(&rt.max_end.to_le_bytes())?;
            w.write_all(&rt.tx_len.to_le_bytes())?;
            w.write_all(&rt.exon_offset.to_le_bytes())?;
            w.write_all(&rt.n_exons.to_le_bytes())?;
            w.write_all(&rt.name_offset.to_le_bytes())?;
            w.write_all(&rt.name_len.to_le_bytes())?;
            w.write_all(&[rt.is_minus, 0u8])?;
        }
        for ex in &self.exons {
            w.write_all(&ex.start.to_le_bytes())?;
            w.write_all(&ex.end.to_le_bytes())?;
        }
        for &co in &self.cum_off {
            w.write_all(&co.to_le_bytes())?;
        }
        w.write_all(&self.tx_name_pool)?;
        w.flush()
    }

    pub fn load(path: &Path) -> io::Result<Self> {
        let data = std::fs::read(path)?;
        if data.len() < 24 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Truncated .txidx header",
            ));
        }
        let mut p = 0usize;
        let read_u32 = |data: &[u8], p: &mut usize| -> io::Result<u32> {
            if *p + 4 > data.len() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "Truncated .txidx",
                ));
            }
            let v = u32::from_le_bytes([data[*p], data[*p + 1], data[*p + 2], data[*p + 3]]);
            *p += 4;
            Ok(v)
        };
        let read_i32 = |data: &[u8], p: &mut usize| -> io::Result<i32> {
            Ok(read_u32(data, p)? as i32)
        };

        let magic = read_u32(&data, &mut p)?;
        let version = read_u32(&data, &mut p)?;
        if magic != MAGIC || version != VERSION {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid .txidx file: {}", path.display()),
            ));
        }
        let n_chr = read_u32(&data, &mut p)? as usize;
        let n_tx = read_u32(&data, &mut p)? as usize;
        let n_ex = read_u32(&data, &mut p)? as usize;
        let pool_sz = read_u32(&data, &mut p)? as usize;

        let mut chr_names = Vec::with_capacity(n_chr);
        for _ in 0..n_chr {
            let len = read_u32(&data, &mut p)? as usize;
            if p + len > data.len() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "Truncated chr name in .txidx",
                ));
            }
            chr_names.push(String::from_utf8_lossy(&data[p..p + len]).into_owned());
            p += len;
        }

        let mut txs = Vec::with_capacity(n_tx);
        for _ in 0..n_tx {
            let chr_id = read_u32(&data, &mut p)?;
            let gtf_idx = read_u32(&data, &mut p)?;
            let min_start = read_i32(&data, &mut p)?;
            let max_end = read_i32(&data, &mut p)?;
            let tx_len = read_i32(&data, &mut p)?;
            let exon_offset = read_u32(&data, &mut p)?;
            let n_exons = read_u32(&data, &mut p)?;
            let name_offset = read_u32(&data, &mut p)?;
            if p + 4 > data.len() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "Truncated RawTx in .txidx",
                ));
            }
            let name_len = u16::from_le_bytes([data[p], data[p + 1]]);
            let is_minus = data[p + 2];
            p += 4;
            txs.push(RawTx {
                chr_id,
                gtf_idx,
                min_start,
                max_end,
                tx_len,
                exon_offset,
                n_exons,
                name_offset,
                name_len,
                is_minus,
            });
        }

        let mut exons = Vec::with_capacity(n_ex);
        for _ in 0..n_ex {
            let start = read_i32(&data, &mut p)?;
            let end = read_i32(&data, &mut p)?;
            exons.push(Exon { start, end });
        }

        let mut cum_off = Vec::with_capacity(n_ex);
        for _ in 0..n_ex {
            cum_off.push(read_i32(&data, &mut p)?);
        }

        if p + pool_sz > data.len() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "Truncated tx_name_pool in .txidx",
            ));
        }
        let tx_name_pool = data[p..p + pool_sz].to_vec();

        Ok(Self {
            chr_names,
            tx_name_pool,
            exons,
            cum_off,
            txs,
        })
    }
}

pub struct TxIndex {
    pub txs: Vec<Transcript>, // sorted in exact STAR header order
    pub exons: Vec<Exon>,
    pub cum_off: Vec<i32>,
    pub tx_name_pool: Vec<u8>,
    pub chr_tx_begin: Vec<u32>,
    pub chr_tx_end: Vec<u32>,
}

impl TxIndex {
    pub fn build_from_raw(raw: RawTxIndex, genome_chrs: &[String]) -> Self {
        let mut gchr_map: FxHashMap<&str, i32> =
            FxHashMap::with_capacity_and_hasher(genome_chrs.len() * 2, Default::default());
        for (i, name) in genome_chrs.iter().enumerate() {
            gchr_map.insert(name.as_str(), i as i32);
        }

        let mut txs: Vec<Transcript> = Vec::with_capacity(raw.txs.len());
        for rt in &raw.txs {
            let chr_name = raw.chr_names[rt.chr_id as usize].as_str();
            let genome_tid = gchr_map.get(chr_name).copied().unwrap_or(-1);
            txs.push(Transcript {
                tx_id: 0,
                gtf_idx: rt.gtf_idx,
                genome_tid,
                min_start: rt.min_start,
                max_end: rt.max_end,
                tx_len: rt.tx_len,
                exon_offset: rt.exon_offset,
                n_exons: rt.n_exons,
                name_offset: rt.name_offset,
                name_len: rt.name_len,
                is_minus: rt.is_minus != 0,
            });
        }

        // Exact STAR transcript header order: (genome_tid, min_start, max_end, gtf_idx)
        // Transcripts on chromosomes missing from genome BAM go at the end (genome_tid == -1)
        txs.sort_unstable_by(|a, b| {
            let ca = if a.genome_tid >= 0 { a.genome_tid as u32 } else { u32::MAX };
            let cb = if b.genome_tid >= 0 { b.genome_tid as u32 } else { u32::MAX };
            ca.cmp(&cb)
                .then_with(|| a.min_start.cmp(&b.min_start))
                .then_with(|| a.max_end.cmp(&b.max_end))
                .then_with(|| a.gtf_idx.cmp(&b.gtf_idx))
        });

        let mut chr_tx_begin = vec![0u32; genome_chrs.len()];
        let mut chr_tx_end = vec![0u32; genome_chrs.len()];

        for (i, tx) in txs.iter_mut().enumerate() {
            let idx = i as u32;
            tx.tx_id = idx;
            if tx.genome_tid >= 0 {
                let gtid = tx.genome_tid as usize;
                if chr_tx_end[gtid] == 0 {
                    chr_tx_begin[gtid] = idx;
                }
                chr_tx_end[gtid] = idx + 1;
            }
        }

        Self {
            txs,
            exons: raw.exons,
            cum_off: raw.cum_off,
            tx_name_pool: raw.tx_name_pool,
            chr_tx_begin,
            chr_tx_end,
        }
    }

    #[inline]
    pub fn tx_name_bytes(&self, tx: &Transcript) -> &[u8] {
        let start = tx.name_offset as usize;
        &self.tx_name_pool[start..start + tx.name_len as usize]
    }

    #[inline]
    pub fn tx_name_with_nul(&self, tx: &Transcript) -> &[u8] {
        let start = tx.name_offset as usize;
        &self.tx_name_pool[start..start + tx.name_len as usize + 1]
    }
}
