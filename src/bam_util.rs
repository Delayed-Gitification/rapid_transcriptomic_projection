use memchr::memchr;

// BAM 4-bit base complement table:
// 0:=, 1:A, 2:C, 3:M, 4:G, 5:R, 6:S, 7:V, 8:T, 9:W, 10:Y, 11:H, 12:K, 13:D, 14:B, 15:N
const BASE_COMP: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

struct SeqRevCompLut {
    swap_comp: [u8; 256],
    comp_nibble_hi: [u8; 256],
    comp_nibble_lo: [u8; 256],
}

const fn build_seq_lut() -> SeqRevCompLut {
    let mut swap_comp = [0u8; 256];
    let mut comp_nibble_hi = [0u8; 256];
    let mut comp_nibble_lo = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        let hi = (i >> 4) & 0xF;
        let lo = i & 0xF;
        swap_comp[i] = (BASE_COMP[lo] << 4) | BASE_COMP[hi];
        comp_nibble_hi[i] = BASE_COMP[hi] << 4;
        comp_nibble_lo[i] = BASE_COMP[lo];
        i += 1;
    }
    SeqRevCompLut {
        swap_comp,
        comp_nibble_hi,
        comp_nibble_lo,
    }
}

static SEQ_LUT: SeqRevCompLut = build_seq_lut();

/// Reverse-complement packed 4-bit BAM sequence of length `l_seq` into `dst` (size `(l_seq + 1) / 2`).
#[inline]
pub fn revcomp_packed_seq(src: &[u8], dst: &mut [u8], l_seq: usize) {
    if l_seq == 0 {
        return;
    }
    let nbytes = (l_seq + 1) >> 1;
    if (l_seq & 1) == 0 {
        for i in 0..nbytes {
            dst[i] = SEQ_LUT.swap_comp[src[nbytes - 1 - i] as usize];
        }
    } else {
        for i in 0..(nbytes - 1) {
            let b_hi = src[nbytes - 1 - i] as usize;
            let b_lo = src[nbytes - 2 - i] as usize;
            dst[i] = SEQ_LUT.comp_nibble_hi[b_hi] | SEQ_LUT.comp_nibble_lo[b_lo];
        }
        dst[nbytes - 1] = SEQ_LUT.comp_nibble_hi[src[0] as usize];
    }
}

/// Reverse quality scores.
#[inline]
pub fn reverse_qual(src: &[u8], dst: &mut [u8]) {
    let n = src.len();
    for i in 0..n {
        dst[i] = src[n - 1 - i];
    }
}

/// Standard SAM/BAM reg2bin (0-based half-open [beg, end)).
#[inline]
pub fn reg2bin(beg: i32, mut end: i32) -> u16 {
    end -= 1;
    if (beg >> 14) == (end >> 14) {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16;
    }
    if (beg >> 17) == (end >> 17) {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16;
    }
    if (beg >> 20) == (end >> 20) {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16;
    }
    if (beg >> 23) == (end >> 23) {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16;
    }
    if (beg >> 26) == (end >> 26) {
        return (((1 << 3) - 1) / 7 + (beg >> 26)) as u16;
    }
    0
}

/// STAR MAPQ from NH.
#[inline]
pub fn star_mapq(nh: u32) -> u8 {
    match nh {
        1 => 255,
        2 => 3,
        3 | 4 => 1,
        _ => 0,
    }
}

/// Fast FNV-1a + Murmur3 finalizer 64-bit hash.
#[inline]
pub fn hash_bytes64(s: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in s {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51afd7ed558ccd);
    h ^= h >> 33;
    h
}

/// Parsed zero-copy view of a raw BAM record body (excluding the 4-byte `block_size`).
pub struct BamRecView<'a> {
    pub tid: i32,
    pub pos: i32,
    pub l_read_name: u8,
    pub n_cigar_op: u16,
    pub flag: u16,
    pub l_seq: i32,
    pub next_tid: i32,
    pub next_pos: i32,

    pub qname_raw: &'a [u8], // includes trailing NUL (length l_read_name)
    pub cigar_bytes: &'a [u8],
    pub seq: &'a [u8],
    pub qual: &'a [u8],

    pub nh: i32, // -1 if absent
    pub hi: i32, // -1 if absent
    pub rg: Option<&'a [u8]>,
}

#[inline]
fn read_i32_le(b: &[u8], off: usize) -> i32 {
    i32::from_le_bytes([b[off], b[off + 1], b[off + 2], b[off + 3]])
}

#[inline]
fn read_u32_le(b: &[u8], off: usize) -> u32 {
    u32::from_le_bytes([b[off], b[off + 1], b[off + 2], b[off + 3]])
}

#[inline]
fn read_u16_le(b: &[u8], off: usize) -> u16 {
    u16::from_le_bytes([b[off], b[off + 1]])
}

#[inline]
fn read_i16_le(b: &[u8], off: usize) -> i16 {
    i16::from_le_bytes([b[off], b[off + 1]])
}

impl<'a> BamRecView<'a> {
    #[inline]
    pub fn qname(&self) -> &'a [u8] {
        let len = (self.l_read_name as usize).saturating_sub(1);
        &self.qname_raw[..len]
    }

    #[inline]
    pub fn cigar_iter(&self) -> impl Iterator<Item = u32> + 'a {
        self.cigar_bytes
            .chunks_exact(4)
            .map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]]))
    }

    /// Full parse (Pass 2): parses fixed header, slices, and NH/HI/RG aux tags.
    pub fn parse(data: &'a [u8]) -> Option<Self> {
        let block_size = data.len();
        if block_size < 32 {
            return None;
        }
        let tid = read_i32_le(data, 0);
        let pos = read_i32_le(data, 4);
        let l_read_name = data[8];
        let n_cigar_op = read_u16_le(data, 12);
        let flag = read_u16_le(data, 14);
        let l_seq = read_i32_le(data, 16);
        let next_tid = read_i32_le(data, 20);
        let next_pos = read_i32_le(data, 24);
        if l_seq < 0 {
            return None;
        }

        let mut off = 32usize;
        let q_end = off + l_read_name as usize;
        let c_end = q_end + (n_cigar_op as usize) * 4;
        let seq_bytes = ((l_seq as usize) + 1) >> 1;
        let s_end = c_end + seq_bytes;
        let qual_end = s_end + l_seq as usize;
        if qual_end > block_size {
            return None;
        }

        let qname_raw = &data[off..q_end];
        let cigar_bytes = &data[q_end..c_end];
        let seq = &data[c_end..s_end];
        let qual = &data[s_end..qual_end];
        off = qual_end;

        let mut nh = -1i32;
        let mut hi = -1i32;
        let mut rg: Option<&'a [u8]> = None;

        while off + 3 <= block_size {
            let t0 = data[off];
            let t1 = data[off + 1];
            let ty = data[off + 2];
            off += 3;
            let mut iv: i64 = 0;
            let mut is_int = false;
            match ty {
                b'A' => {
                    if off + 1 > block_size {
                        break;
                    }
                    off += 1;
                }
                b'c' => {
                    if off + 1 > block_size {
                        break;
                    }
                    iv = (data[off] as i8) as i64;
                    is_int = true;
                    off += 1;
                }
                b'C' => {
                    if off + 1 > block_size {
                        break;
                    }
                    iv = data[off] as i64;
                    is_int = true;
                    off += 1;
                }
                b's' => {
                    if off + 2 > block_size {
                        break;
                    }
                    iv = read_i16_le(data, off) as i64;
                    is_int = true;
                    off += 2;
                }
                b'S' => {
                    if off + 2 > block_size {
                        break;
                    }
                    iv = read_u16_le(data, off) as i64;
                    is_int = true;
                    off += 2;
                }
                b'i' => {
                    if off + 4 > block_size {
                        break;
                    }
                    iv = read_i32_le(data, off) as i64;
                    is_int = true;
                    off += 4;
                }
                b'I' => {
                    if off + 4 > block_size {
                        break;
                    }
                    iv = read_u32_le(data, off) as i64;
                    is_int = true;
                    off += 4;
                }
                b'f' => {
                    if off + 4 > block_size {
                        break;
                    }
                    off += 4;
                }
                b'Z' | b'H' => {
                    let Some(rel) = memchr(0, &data[off..block_size]) else {
                        break;
                    };
                    if ty == b'Z' && t0 == b'R' && t1 == b'G' {
                        rg = Some(&data[off..off + rel]);
                    }
                    off += rel + 1;
                }
                b'B' => {
                    if off + 5 > block_size {
                        break;
                    }
                    let sub = data[off];
                    let cnt = read_u32_le(data, off + 1) as usize;
                    off += 5;
                    let sz = match sub {
                        b'c' | b'C' => 1,
                        b's' | b'S' => 2,
                        _ => 4,
                    };
                    let skip = cnt.saturating_mul(sz);
                    if off + skip > block_size {
                        break;
                    }
                    off += skip;
                }
                _ => break,
            }
            if is_int {
                if t0 == b'N' && t1 == b'H' {
                    nh = iv as i32;
                } else if t0 == b'H' && t1 == b'I' {
                    hi = iv as i32;
                }
            }
        }

        Some(Self {
            tid,
            pos,
            l_read_name,
            n_cigar_op,
            flag,
            l_seq,
            next_tid,
            next_pos,
            qname_raw,
            cigar_bytes,
            seq,
            qual,
            nh,
            hi,
            rg,
        })
    }

    /// Fast Pass-1 parse: scans aux ONLY for NH and HI, returning early if NH == 1.
    pub fn parse_pass1(data: &'a [u8]) -> Option<Self> {
        let block_size = data.len();
        if block_size < 32 {
            return None;
        }
        let tid = read_i32_le(data, 0);
        let pos = read_i32_le(data, 4);
        let l_read_name = data[8];
        let n_cigar_op = read_u16_le(data, 12);
        let flag = read_u16_le(data, 14);
        let l_seq = read_i32_le(data, 16);
        let next_tid = read_i32_le(data, 20);
        let next_pos = read_i32_le(data, 24);
        if l_seq < 0 {
            return None;
        }

        let q_end = 32 + l_read_name as usize;
        let c_end = q_end + (n_cigar_op as usize) * 4;
        let qual_end = c_end + (((l_seq as usize) + 1) >> 1) + l_seq as usize;
        if qual_end > block_size {
            return None;
        }

        let qname_raw = &data[32..q_end];
        let cigar_bytes = &data[q_end..c_end];
        let mut off = qual_end;

        let mut nh = -1i32;
        let mut hi = -1i32;

        while off + 3 <= block_size {
            let t0 = data[off];
            let t1 = data[off + 1];
            let ty = data[off + 2];
            off += 3;
            let mut iv: i64 = 0;
            let mut is_int = false;
            match ty {
                b'A' => {
                    if off + 1 > block_size {
                        break;
                    }
                    off += 1;
                }
                b'c' => {
                    if off + 1 > block_size {
                        break;
                    }
                    iv = (data[off] as i8) as i64;
                    is_int = true;
                    off += 1;
                }
                b'C' => {
                    if off + 1 > block_size {
                        break;
                    }
                    iv = data[off] as i64;
                    is_int = true;
                    off += 1;
                }
                b's' => {
                    if off + 2 > block_size {
                        break;
                    }
                    iv = read_i16_le(data, off) as i64;
                    is_int = true;
                    off += 2;
                }
                b'S' => {
                    if off + 2 > block_size {
                        break;
                    }
                    iv = read_u16_le(data, off) as i64;
                    is_int = true;
                    off += 2;
                }
                b'i' => {
                    if off + 4 > block_size {
                        break;
                    }
                    iv = read_i32_le(data, off) as i64;
                    is_int = true;
                    off += 4;
                }
                b'I' => {
                    if off + 4 > block_size {
                        break;
                    }
                    iv = read_u32_le(data, off) as i64;
                    is_int = true;
                    off += 4;
                }
                b'f' => {
                    if off + 4 > block_size {
                        break;
                    }
                    off += 4;
                }
                b'Z' | b'H' => {
                    let Some(rel) = memchr(0, &data[off..block_size]) else {
                        break;
                    };
                    off += rel + 1;
                }
                b'B' => {
                    if off + 5 > block_size {
                        break;
                    }
                    let sub = data[off];
                    let cnt = read_u32_le(data, off + 1) as usize;
                    off += 5;
                    let sz = match sub {
                        b'c' | b'C' => 1,
                        b's' | b'S' => 2,
                        _ => 4,
                    };
                    let skip = cnt.saturating_mul(sz);
                    if off + skip > block_size {
                        break;
                    }
                    off += skip;
                }
                _ => break,
            }
            if is_int {
                if t0 == b'N' && t1 == b'H' {
                    nh = iv as i32;
                    if nh == 1 || hi >= 0 {
                        break;
                    }
                } else if t0 == b'H' && t1 == b'I' {
                    hi = iv as i32;
                    if nh >= 0 {
                        break;
                    }
                }
            }
        }

        Some(Self {
            tid,
            pos,
            l_read_name,
            n_cigar_op,
            flag,
            l_seq,
            next_tid,
            next_pos,
            qname_raw,
            cigar_bytes,
            seq: &[],
            qual: &[],
            nh,
            hi,
            rg: None,
        })
    }
}
