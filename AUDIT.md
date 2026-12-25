# Audit Log (`AUDIT.md`)

Chronological record of investigation, implementation, bugs found, dead ends, and verification.

## 1. Initial Inspection & STAR Convention Discovery
- Inspected `PROMPT.md`, `score.py`, `prototype_slow.py`, and the 100-read genome/truth BAMs in the reference test dataset directory (`data/`).
- Checked system toolchain: macOS arm64 (10 cores, 16 GB RAM, 24 GiB free disk), `clang` 15.0.0, `python3`, `make`, `curl`, `docker` (daemon not running); no `rustc`, `cmake`, or `samtools` preinstalled.
- **Discovery 1 (Exact STAR transcript header order)**: Tested sort-key hypotheses against all 252,798 human and 149,443 mouse `@SQ` entries in the truth BAM headers. Confirmed **0 mismatches** using `(genome_bam_chr_idx, min_exon_start, max_exon_end, gtf_appearance_order)`. This eliminates any need to copy transcript lists from truth files and guarantees monotone genomic start order per chromosome for streaming sort.
- **Discovery 2 (STAR `TLEN` formula)**: On `mouse_paired.truth.100.bam` read `SRR32566338.22670510`, `max(end) - min(start)` gave `143` while truth had `115`. Verified against STAR's `--outSAMtlen 1` default: `TLEN = rev_mate_end - fwd_mate_start`, signed `+` for the forward-strand mate on the transcript and `-` for the reverse-strand mate.

## 2. Pass 1 — Initial C++20 Prototype (`v0` & `v1`)
- Built initial C++20 converter (`src/Makefile`, `bam_util.hpp`, `bgzf.hpp`, `gtf_index.hpp`, `main.cpp`) with vendored `libdeflate` v1.23.
- **Workspace cleanup**: Ensured all build artifacts, indices, and reports stay strictly inside this repository (`rapid_transcriptomic_projection/`), leaving the external test data directory completely untouched.
- **Result (`v0`)**: Hit an exact 100% match to STAR's transcriptome alignments on all 3 × 100-read and all 3 × medium datasets (7,255,847 / 7,255,847 records) on the first run (`4.32s` wall, `7.72 CPU-s` on `human_paired.medium`).
- **Optimization (`v1`)**: Replaced `OutRec` (5 heap containers/record) with flat pre-serialized `TxBucket` byte buffers + 24-byte POD `BucketRec`, cached minus-strand reverse-complement, transparent `string_view` lookups, and Pass-1 `NH == 1` early exit. Cut `human_paired.medium` to `3.05s` wall / `6.40 CPU-s`.
- **Two bugs caught during `v1` testing**:
  1. `1t` vs `4t` `.bai` comparison failed at byte 1305: `BgzfWriter::write_bam_record` checked `cur_idx_ == start_blk`, which wrapped to `0 == 0` on single-threaded batch boundaries (`batch_size_ == 1`).
  2. Memory scaling test (`scale_join` 1×, 4×, 10×) showed peak footprint growing linearly (`467 MB -> 914 MB -> 2,600 MB`) because unmatched orphan PE mates remained in `pending_pos_counts` until chromosome end, stalling `flush_cursor` and holding an entire chromosome in `buckets[]`.

## 3. Rust Conversion & Bounded Memory (`v2`, Primary Implementation)
- Per user request, installed a self-contained minimal Rust toolchain under `.toolchain/` (excluded via `.gitignore`) and converted the entire project to Rust (`Cargo.toml`, `src/{lib,main,bam_util,bgzf,gtf_index,multi_table,spill}.rs`, `src/bin/scale_join.rs`) using `libdeflater` (`libdeflate`) + persistent `rayon` thread pool.
- Fixed both `v1` issues:
  - Monotonic `block_seq` tracking + pre-flush `SpanStart` events + sorted `.bai` bin IDs -> **100% byte-for-byte identical `.bam` and `.bai`** across 1, 4, and 8 threads.
  - Min-heap orphan mate eviction (`rec.pos > pm.next_pos`) + `--max-mem` bucket spill-to-disk with deterministic k-way `BinaryHeap` merge and RAII cleanup -> bounded memory (`363 MB` @ 1×, `795 MB` @ 4×, `866 MB` @ 10×, `969 MB` @ 27× / 116.55M output records).
- Verified `--max-mem 4G` (0 spills) == `--max-mem 64M` (2 spills) byte-for-byte on both `.bam` and `.bam.bai`.
- Added multi-stage Linux x86-64 `Dockerfile`, `.gitignore`, `README.md`, and archived the C++ prototype reference in `old_cpp_implementation/`.

## 4. Benchmarking & Independent Verification
- Ran 3× repeated benchmarks across all 3 medium datasets at 1, 4, and 8 threads (`0.0183–0.0266 CPU-hr/GiB`), plus compression levels 0–6 and phase profiling.
- Ran a separate **Independent Verifier** subagent:
  - Clean rebuild from scratch (`cargo clean && cargo build --release`): **0 warnings, 0 errors**.
  - Re-ran `score.py` on all 6 datasets: **6/6 PASS** (exact match to STAR's transcriptome alignments, 0 missing, 0 extra).
  - Validated BGZF integrity, coordinate sort order, and `.bai` binary structure on all 6 outputs: **6/6 PASS**.
  - Verified 1t/4t/8t determinism, `--out -` stdout piping, `-u` uncompressed output: **ALL PASS**.
  - Synthesized and verified all 7 adversarial edge cases (empty BAM, unspliced reads, 20-place multi-mapper, dual-end soft clips, 1-exon transcript + overhang + STAR quirk, missing chromosomes, forced `--max-mem 1K`/`64K` spills): **7/7 PASS**, zero leftover temp files.
