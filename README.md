# `bam2tx` — Rapid Exact Genome-to-Transcriptome BAM Projection

`bam2tx` is a high-performance Rust CLI tool that projects a coordinate-sorted genomic BAM file (e.g., STAR genome alignments) into a coordinate-sorted, `.bai`-indexed transcriptome BAM file that is **exact (100% match, 0 missing, 0 extra)** to STAR's own `--quantMode TranscriptomeSAM` transcriptome alignments — without realignment or external `samtools collate` / `samtools sort` steps.

### Headline Speed & Efficiency
- **~31–41× lower CPU cost** than `samtools collate + mudskipper + samtools sort` (**0.018–0.025 CPU-hours per GiB** of input vs. ~0.75 CPU-hours/GB baseline, output coordinate-sorted and `.bai`-indexed included).
- **1.4–1.75 million output alignments/sec** at 4 threads (`human_paired.medium`: **4.32M output records in 2.98s**; 27× scaled stress test: **116.55M output records in 66.7s** in **~969 MB** peak memory footprint).
- **Byte-for-byte deterministic** across 1, 4, and 8 threads and with or without disk spilling (`--max-mem`).

## Key Features
- **Exact Parity with STAR's Transcriptome Alignments**: Exact 100% match to STAR's `--quantMode TranscriptomeSAM` output at LEVEL 1 (placement, strand, CIGAR) and LEVEL 2 (mate fields, `TLEN`, `MAPQ`, `NH`, pair flags, sequence/qualities, and exact `@SQ` header transcript order) across all 7,255,847 test records (`human_single`, `human_paired`, `mouse_paired`; 0 missing, 0 extra).
- **Multi-threaded `libdeflate` BGZF I/O**: Uses `libdeflater` (`libdeflate`) with a persistent `rayon` thread pool for parallel BGZF decompression and compression (levels `0`–`12`, including `-u` uncompressed and `-` stdout piping).
- **Single-Stream Coordinate Sort & On-the-Fly `.bai`**: Exploits STAR's genomic-coordinate transcript header ordering to maintain a sweep-line active transcript window and emit coordinate-sorted BAM + `.bai` directly on the fly.
- **Byte-for-Byte Deterministic**: Produces identical `.bam` and `.bam.bai` outputs across 1, 4, and 8 threads, and with or without disk spilling.
- **Bounded Memory (`--max-mem`)**: Evicts orphan paired-end mates immediately once the sweep-line passes `PNEXT`, and spills active sort buckets to disk with deterministic k-way merge when the active bucket buffer exceeds the spill threshold.

## Building

### Local (macOS / Linux)
Requires Rust (edition 2021+) and a C compiler (`clang` or `gcc`) to compile `libdeflate` via `libdeflater` (no `cmake` or `htslib` required):

```bash
cargo build --release
```

The binary is built at `target/release/bam2tx`.

### Linux x86-64 (Docker)
```bash
docker build --platform linux/amd64 -t bam2tx:linux-x86_64 .

# Optionally extract the standalone binary:
docker create --name tmp bam2tx:linux-x86_64 \
  && docker cp tmp:/usr/local/bin/bam2tx ./bam2tx-linux-x86_64 \
  && docker rm tmp
```

## Usage

### 1. Build a reusable species annotation index (once per GTF)
```bash
bam2tx --gtf human.gtf.gz --build-index human.txidx
```

### 2. Project a coordinate-sorted genomic BAM to a sorted transcriptome BAM (+ `.bai`)
```bash
bam2tx \
  --index human.txidx \
  --in sample.Aligned.sortedByCoord.out.bam \
  --out sample.toTranscriptome.sorted.bam \
  --threads 4 \
  --level 1 \
  --max-mem 1G \
  --bai
```

You can also pass `--gtf <annotations.gtf[.gz]>` directly instead of `--index`, write uncompressed BGZF with `-u` / `--uncompressed`, or stream to stdout with `--out -`:

```bash
bam2tx --index human.txidx --in sample.bam --out - --threads 4 -u | downstream_quantifier
```

### CLI Options
| Flag | Description |
|---|---|
| `--gtf, -g <path>` | Input GTF annotation (plain or `.gz`) |
| `--index, -x <path>` | Prebuilt binary `.txidx` annotation index (faster startup via `mmap`) |
| `--build-index <path>` | Build a `.txidx` index from `--gtf` and exit |
| `--in, -i <path>` | Input coordinate-sorted genomic BAM |
| `--out, -o <path>` | Output coordinate-sorted transcriptome BAM, or `-` for stdout |
| `--threads, -t <N>` | Number of worker threads for BGZF decompression/compression (default: `1`) |
| `--level, -l <0..12>` | `libdeflate` BGZF compression level (default: `1`, best CPU-per-GB) |
| `--uncompressed, -u` | Uncompressed BGZF output (equivalent to `--level 0`) |
| `--bai` | Generate a `.bai` index (`<out>.bai`) on the fly |
| `--max-mem <size>` | Spill-budget control (e.g. `256M`, `1G`, `4G`); triggers bucket spill-to-disk at 60% of this value |
| `--tmp-dir <dir>` | Directory for temporary spill runs (cleaned up automatically on exit) |
| `--profile` | Print phase-by-phase timing, spill counts, and orphan eviction stats to stderr |

> **Note on `--max-mem`:** `--max-mem` bounds the active output sort-bucket spill threshold (`60%` of `--max-mem`), not total process RSS. Total RSS also includes the fixed transcript index (~60–90 MB for human Ensembl 109), BGZF thread-pool buffers (~20–40 MB), in-flight same-chromosome PE mates, and the compact Pass-1 multi-mapper table (only reads with `NH > 1`).

## Performance Summary (Apple Silicon arm64, level 1, sorted + `.bai`)
| Dataset | Input Size | Input Records | Output Records | Wall (4t) | CPU-s (1t) | CPU-hr / GiB | Peak Footprint |
|---|---:|---:|---:|---:|---:|---:|---:|
| `human_single.medium` | 11.8 MB | 253,565 | 1,078,947 | 0.55 s | 1.01 s | **0.0254** | 151 MB |
| `human_paired.medium` | 77.4 MB | 1,032,266 | 4,316,816 | 2.98 s | 6.19 s | **0.0238** | 371 MB |
| `mouse_paired.medium` | 42.8 MB | 950,429 | 1,860,084 | 1.42 s | 2.63 s | **0.0183** | 198 MB |

See [RESULTS.md](RESULTS.md), [BENCHMARK.md](BENCHMARK.md), and [AUDIT.md](AUDIT.md) for full accuracy tables, compression trade-offs, 27× (116.5M output records) memory scaling, and independent verification results.

## Repository Layout
- `src/` — Primary Rust implementation (`bam2tx` + `scale_join` benchmark helper)
- `Dockerfile` — Multi-stage Linux x86-64 release build
- `old_cpp_implementation/` — Archived initial C++20 prototype (pre-Rust conversion)
- `RESULTS.md`, `BENCHMARK.md`, `AUDIT.md` — Full accuracy, performance, optimization, and audit logs
