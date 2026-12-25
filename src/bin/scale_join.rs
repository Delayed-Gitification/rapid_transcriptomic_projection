use std::env;
use std::path::Path;
use std::process;

use bam2tx::bgzf::{make_thread_pool, BgzfReader, BgzfWriter};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    if args.len() < 4 {
        eprintln!("Usage: scale_join <in.bam> <out.bam> <copies> [threads=4]");
        process::exit(1);
    }
    let in_path = &args[1];
    let out_path = &args[2];
    let copies: usize = args[3].parse()?;
    let threads: usize = if args.len() >= 5 {
        args[4].parse()?
    } else {
        4
    };

    let pool = make_thread_pool(threads)?;
    let mut reader = BgzfReader::open(Path::new(in_path), threads, pool.clone())?;
    let mut writer = BgzfWriter::create(out_path, 1, threads, false, pool)?;

    // Copy header verbatim
    let mut magic = [0u8; 4];
    reader.read_exact_or_eof(&mut magic)?;
    writer.write_bytes(&magic)?;

    let mut b4 = [0u8; 4];
    reader.read_exact_or_eof(&mut b4)?;
    writer.write_bytes(&b4)?;
    let l_text = i32::from_le_bytes(b4).max(0) as usize;
    if l_text > 0 {
        let mut txt = vec![0u8; l_text];
        reader.read_exact_or_eof(&mut txt)?;
        writer.write_bytes(&txt)?;
    }

    reader.read_exact_or_eof(&mut b4)?;
    writer.write_bytes(&b4)?;
    let n_ref = i32::from_le_bytes(b4).max(0) as usize;
    let mut tmp = Vec::new();
    for _ in 0..n_ref {
        reader.read_exact_or_eof(&mut b4)?;
        writer.write_bytes(&b4)?;
        let l_name = i32::from_le_bytes(b4).max(0) as usize;
        tmp.resize(l_name + 4, 0);
        reader.read_exact_or_eof(&mut tmp)?;
        writer.write_bytes(&tmp)?;
    }
    writer.flush_block_boundary()?;

    let prefixes: Vec<Vec<u8>> = (0..copies)
        .map(|k| format!("c{k}_").into_bytes())
        .collect();

    let mut raw = Vec::with_capacity(4096);
    let mut out = Vec::with_capacity(4096);
    let mut n_in = 0u64;

    while reader.read_bam_record(&mut raw)? {
        n_in += 1;
        let orig_lrn = raw[8] as usize;
        let bsz = raw.len();
        for pfx in &prefixes {
            let new_lrn = (orig_lrn + pfx.len()) as u8;
            let new_bsz = (bsz + pfx.len()) as u32;
            out.clear();
            out.extend_from_slice(&new_bsz.to_le_bytes());
            out.extend_from_slice(&raw[..32]);
            out[4 + 8] = new_lrn;
            out.extend_from_slice(pfx);
            out.extend_from_slice(&raw[32..]);
            writer.write_bytes(&out)?;
        }
    }
    writer.close()?;

    eprintln!(
        "Generated {} ({} records, {:.2} MB)",
        out_path,
        n_in * copies as u64,
        writer.bytes_written() as f64 / (1024.0 * 1024.0)
    );
    Ok(())
}
