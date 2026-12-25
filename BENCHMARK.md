# Benchmark & Optimization Log (`BENCHMARK.md`)

All timings below are measured on `human_paired.medium` (`77.44 MB` input, `1,032,266` genomic records -> `4,316,816` transcriptome records, `269.9 MB` level-1 BGZF output + `.bai`), Apple Silicon `arm64`, 4 threads (unless noted).

| Version | Language / I/O | Wall (4t) | CPU (user+sys) | CPU-hr / GiB | Peak Footprint (1×) | Peak Footprint (10×) | Status | Why Kept / Dropped |
|---|---|---:|---:|---:|---:|---:|---|---|
| **Baseline** (`samtools collate + mudskipper + samtools sort`) | C/Rust pipeline | — | — | ~0.75 | — | — | Baseline | Target to beat (< 0.08 CPU-hr/GB). |
| **`prototype_slow.py`** | Python (`gzip`) | ~180 s+ | ~180 s+ | ~0.69 | — | — | Reference | LEVEL 1 only, proves conversion rule. |
| **C++ `v0`** | C++20 + vendored `libdeflate` v1.23 (per-batch threads, `OutRec` with 5 heap allocs/rec) | 4.32 s | 7.72 s | 0.0297 | 248 MB | *(unbounded)* | Archived | First 100.0000% PASS on all 6 datasets; 21.5M `malloc`/`free` calls in Pass 2 + `.bai` `unordered_map` non-determinism across threads. |
| **C++ `v1`** | C++20 + `libdeflate`, flat pre-serialized `TxBucket` arenas, cached minus-strand revcomp, Pass-1 `NH=1` early exit, sorted flat BAI bins | 3.05 s | 6.40 s | 0.0246 | 467 MB | 2,600 MB | Archived (`old_cpp_implementation/`) | Cut wall time 30% and instructions 22% (55.9B -> 43.9B). Exposed two bugs: (1) `.bai` batch-boundary bug on `1t` vs `4t`; (2) orphan PE mates stalled `flush_cursor`, causing linear memory growth (2.60 GB at 10×). |
| **Rust `v2` (Final)** | Rust (`libdeflater` + persistent `rayon` thread pool, flat `TxBucket`, orphan PE mate min-heap eviction, `--max-mem` disk spill + k-way merge, compact `MultiTable` arena, monotonic `block_seq` BAI) | **2.98 s** (2.30 s @ 8t) | **6.38 s** (6.19 s @ 1t) | **0.0238** (1t) / **0.0246** (4t) | **363 MB** | **866 MB** (969 MB @ 27× / 116.5M recs) | **KEPT (Primary)** | Fastest overall, 0 compiler warnings, 100.0000% PASS on all 6 datasets + 7 adversarial edge cases, byte-for-byte identical `.bam` + `.bai` across 1/4/8 threads and spill/no-spill, bounded memory well under 8 GB for 40 GB inputs. |

## Key Optimization Insights
1. **Eliminating external sort via STAR's header order**: Proved that STAR orders `@SQ` transcripts strictly by `(genome_bam_chr_idx, min_exon_start, max_exon_end, gtf_appearance_order)` (0 mismatches across 252,798 human + 149,443 mouse transcripts). This enables a single-stream coordinate-sorted flush window with zero `samtools sort`.
2. **Pass 1 `NH == 1` fast-path**: Skipping uniquely-mapped genomic reads (~85–95% of reads) during Pass 1 keeps Pass 1 to ~215 ms on 77 MB input and keeps `MultiTable` tiny (22,180 entries for `human_paired.medium`).
3. **Zero per-record heap allocations in Pass 2**: Pre-serializing BAM records directly into per-transcript flat byte buffers (`TxBucket`) + sorting 24-byte POD `BucketRec` descriptors removed >21M allocations and cut Pass-2 CPU time by ~30%.
4. **Orphan mate eviction + spill-to-disk**: Evicting unmatched PE mates immediately when `rec.pos > pm.next_pos` unblocked `flush_cursor` along every chromosome, and spilling active buckets at `60%` of `--max-mem` flattened peak memory from 2.60 GB (unbounded 10×) down to 866 MB (10×) and 969 MB (27× / 116.5M output records).
5. **`libdeflate` level 1 dominance**: Profiling level 0 vs level 1 showed ~59% of total CPU is BGZF compression; using `libdeflate` at level 1 with a persistent `rayon` thread pool hits `0.0183–0.0254 CPU-hr/GiB` across all three medium datasets.
