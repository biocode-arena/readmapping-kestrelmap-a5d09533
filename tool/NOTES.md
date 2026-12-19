# KestrelMap

KestrelMap (`0.1.0`) is an original pure C++17 CPU DNA read mapper supporting paired-end Illumina, ONT, and HiFi reads via technology-specific seed-chain-align presets.

## Algorithm

KestrelMap combines deterministic canonical minimizer indexing, collinear anchor chaining, banded affine-gap Gotoh dynamic programming, paired-end fragment auto-calibration with mate-guided rescue (for Illumina), and empirical-Bayes Phred-scaled MAPQ calibration.

### Seeding and Reference Indexing

Canonical k-mer minimizers `(k, w)` are extracted from each contig in parallel using fixed-size overlapping chunks (`2 Mbp` chunks with `k + w + 16` bp overlap so chunk borders match sequential extraction exactly) and partitioned into radix buckets (`64`, `256`, or `1024` partitions depending on reference length). For `k <= 15`, raw seeds are bit-packed into a single 64-bit integer `(kmer << 33) | (pos << 1) | strand` to halve Phase 1 peak memory and allow single-integer sorting; for `k > 15`, seeds use `{kmer, pos, strand}`. Each partition is sorted deterministically by `(kmer, pos, strand)`, deduplicated, and compiled into a per-partition open-addressing hash table storing the exact canonical k-mer (zero hash collisions). Single-occurrence seeds are stored inline; multi-occurrence seeds index a flat 32-bit position array with bit-packed strand flags. Exact occurrence counts are retained even when seed expansion is capped so repetitive seeds remain accounted for in scoring and MAPQ estimation.

Technology presets (`MapperConfig::for_tech` in `src/mapper.hpp`):
- `illumina`: `k=15, w=5` for references `<= 250 Mbp` and `k=15, w=10` above `250 Mbp`; alignment scoring `(match=+2, mismatch=-4, gap_open=6, gap_extend=1, end_bonus=10)`; Pass 1 band half-width `10` (automatically re-aligned at width `40` whenever a soft-clip or indel within 4 bp of the band edge occurs); occurrence caps `250` (Pass 1) and `1500` (Pass 2).
- `ont`: `k=15, w=10`; scoring `(+2, -4, 4, 2, end_bonus=10, zdrop=400)`; band half-widths `96`/`128`; occurrence caps `500`/`2000`; chaining bandwidth `2000`.
- `hifi`: `k=19, w=19`; scoring `(+2, -4, 6, 2, end_bonus=10, zdrop=400)`; band half-widths `64`/`96`; occurrence caps `500`/`2000`; chaining bandwidth `1000`.

Note: `src/index.hpp` also includes an unused optional open-syncmer code path; all three execution profiles run canonical minimizers.

### Chaining and Alignment

Query minimizers are matched against forward and reverse-complement strands (handling palindromic k-mers on both strands). To prevent `O(copies * minimizers)` blowup inside high-copy repeats on Illumina reads, all low-copy seeds (`occ <= 100`) are expanded while high-copy seeds (`100 < occ <= occ_cap`) are subsampled (up to 10 evenly spaced lowest-copy minimizers when fewer than 3 low-copy seeds exist, or up to 2 otherwise).

- **Illumina paired-end**: A deterministic prefix of up to `2000` read pairs calibrates orientation (`FR`, `RF`, or `FF`), fragment mean/standard deviation (robust IQR trimming), `[min_ins, max_ins]`, and empirical library edit rate `lib_err_rate`. Pass 1 chains collinear anchors on each `(contig, strand)`, skips low-scoring noise chains using a half-read ungapped screen when a strong primary alignment exists, and aligns with a provably exact ungapped fast path (`mm <= 1`) or branch-light banded semi-global Gotoh DP with end-bonus-aware local trimming (soft-clipping). Mate-guided rescue uses a stamp-array 7-mer diagonal voter inside the expected insert window (top 3 peaks, band width `40`) before triggering Pass 2a (higher occurrence cap `1500`, no neighbor probing) or Pass 2b (1-mismatch neighbor probes for missing or low-scoring mates). Concordant pairs are scored jointly with a capped Gaussian insert-size penalty and compared against the best unpaired score minus `unpaired_pen = 17`.
- **ONT and HiFi single-end**: Anchors are chained with a minimap2-style concave gap penalty (`0.01 * k * dd + 0.5 * log2(dd + 1)`), partitioned into primary and overlapping secondary chains at distinct loci using forward-query coordinates, and aligned across internal gaps (`<= 3000 bp` span, `|dr - dq| <= 1500 bp`) with banded global Gotoh DP plus Z-drop banded left/right overhang extension (capped at `4096 bp`).

### MAPQ Calibration

MAPQ is clamped to `[0, 60]` (never `255`). For Illumina, score gaps between the best placement and the best alternative placement at a distinct locus (or unpaired score) are converted to Phred units using empirical-Bayes per-SNP log-odds derived from `lib_err_rate` (clamped to `[0.004, 0.12]`, `q_per_snp = clamp(10 * log10(3 / p_eff), 12, 29)`), scaled by alignment identity, adjusted by `-10 * log10(n_ties)` for near-ties, and guarded against unpaired-penalty inflation. When a winning alignment has no low-copy anchor seed (`occ <= 20`) and seeds were dropped at `occ_cap`, MAPQ is capped at `15` to avoid confident false calls inside high-copy unresolved repeats while preserving high MAPQ for uniquely anchored boundary reads. For ONT and HiFi, MAPQ blends score-gap and score-ratio terms with seed count, tie count, and repeat-cap safeguards.

### Determinism

Reference extraction, partition sorting, insert-size calibration, chain tie-breaking, candidate ordering, and batch-ordered SAM output (fixed batches of `512` pairs for Illumina and `32` reads for ONT/HiFi flushed strictly in input order) are completely deterministic. Runs produce byte-for-byte identical SAM output across 1, 4, and 8 threads.

## Workflow

Inputs:
- Reference FASTA (`<ref.fa>`)
- Tab-separated manifest (`<manifest.tsv>`) with header `sample`, `tech`, `files`; FASTQ paths are resolved relative to the manifest directory (`R1,R2` for `illumina`; one file for `ont` or `hifi`). Plain and gzip-compressed (including concatenated multi-member/BGZF) FASTQ files are supported.
- Output SAM path (`<out.sam>`)
- Thread count (`<threads>`)

Stages and source files:
1. `build.sh`: compiles `src/main.cpp` (with header modules in `src/`) to `bin/kestrelmap` using `${CXX:-g++} -O3 -std=c++17 -pthread -Wall -Wextra`. Zero external compression or bioinformatics libraries are required.
2. `run.sh`: invokes `bin/kestrelmap <ref.fa> <manifest.tsv> <out.sam> <threads>` (running `build.sh` first only if `bin/kestrelmap` does not yet exist).
3. `src/seq.hpp`: uppercase IUPAC-preserving FASTA loader, contig offset mapping, 2-bit DNA conversion, invertible 64-bit hash, and exact IUPAC complement tables (`ACGTRYMKBDHV` -> `TGCAYRKMVHDB`).
4. `src/gzip_reader.hpp`: self-contained C++17 RFC 1952 gzip (multi-member/BGZF capable) and RFC 1951 DEFLATE (stored, fixed Huffman, dynamic Huffman) streaming reader with automatic plain-text fallback and FASTQ record parser (stripping `/1` or `/2` suffixes for paired reads).
5. `src/index.hpp`: deterministic multi-threaded canonical minimizer extractor, radix partitioning (8-byte packed seeds for `k <= 15`), sorting, deduplication, and per-partition open-addressing hash table.
6. `src/align.hpp`: exact ungapped short-read fast path, branch-light banded semi-global Gotoh DP with reusable scratch buffers and end-bonus soft-clip trimming, banded global Gotoh DP, Z-drop banded extension DP, CIGAR merging, and exact `NM` computation.
7. `src/mapper.hpp`: technology presets, insert-size and edit-rate calibration, high-copy seed subsampling, chaining, local 7-mer mate rescue, paired-end joint scoring, long-read chaining/alignment, MAPQ calibration, and SAM record serialization.
8. `src/main.cpp`: CLI parsing, manifest loading, index caching per preset, ordered wave-parallel batch scheduling, and SAM header/record output.

Output:
- Plain SAM (`@HD`, `@SQ`, `@PG` headers) containing one primary record per input read/mate (no secondary or supplementary records), 1-based positions, valid in-bounds end-clipped CIGARs (`M`, `I`, `D`, `S`), exact oriented `SEQ` and `QUAL`, exact `NM:i:` tags on mapped records, and mate flags (`0x1`, `0x2`, `0x4`, `0x8`, `0x10`, `0x20`, `0x40`, `0x80`), `RNEXT`, `PNEXT`, and `TLEN` for paired Illumina reads.

## References

- Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*, 34(18), 3094–3100. (Canonical minimizers, concave gap chaining, chain overlap masking, Z-drop extension.)
- Li, H. (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv:1303.3997*. (Seed-and-extend short-read strategy, end-bonus clipping, paired-end rescue and joint scoring concepts.)
- Gotoh, O. (1982). An improved algorithm for matching biological sequences. *Journal of Molecular Biology*, 162(3), 705–708. (Affine-gap dynamic programming.)
- Deutsch, P. (1996). RFC 1951: DEFLATE Compressed Data Format Specification version 1.3; RFC 1952: GZIP file format specification version 4.3. (Pure C++ streaming gzip decompression.)

## Development results

All builds and tests were run from a separate copy of `mapper/` (`cp -r mapper test_final && ./test_final/build.sh`) using `/opt/nbb-agent-env/bin/g++` (GCC 15.3.0) on an AMD EPYC 7543 host (8 threads allocated). Wall time includes reference loading, index construction, FASTQ decompression, calibration, alignment, and SAM writing.

### Supplied development dataset (`../dev/mini`)

Dataset properties: 17 contigs (`12,157,105` bp total), 300,000 paired-end 100 bp Illumina reads (`600,000` total reads, FR orientation, mean insert `354.9` bp, std `94.2` bp, ~3.7% substitution divergence plus frequent small/multi-bp indels; all 600,000 reads eligible).

Commands:
```sh
rm -rf test_final && cp -r mapper test_final && ./test_final/build.sh
/usr/bin/time -f "mini_t8_wall=%e maxrss_kb=%M" ./test_final/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv bench/mini/final_t8.sam 8
/usr/bin/time -f "mini_t4_wall=%e maxrss_kb=%M" ./test_final/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv bench/mini/final_t4.sam 4
/usr/bin/time -f "mini_t1_wall=%e maxrss_kb=%M" ./test_final/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv bench/mini/final_t1.sam 1
cmp bench/mini/final_t1.sam bench/mini/final_t4.sam && cmp bench/mini/final_t4.sam bench/mini/final_t8.sam
python3 -c 'import sys; sys.path.insert(0, ".."); import score; print(score.score_run("../dev/mini", "bench/mini/final_t8.sam", "../dev/mini", 0))'
```

Measured results (final v0.1.0, `k=15, w=5`):
- Wall time / peak RSS: `4.53 s` / `172,532 KiB` (8 threads); `7.84 s` / `153,936 KiB` (4 threads); `25.62 s` / `151,168 KiB` (1 thread).
- Determinism: byte-for-byte identical output across 1, 4, and 8 threads.
- `f1`: `0.971212`, `precision`: `0.971212`, `recall`: `0.971212`, `frac_mapped`: `1.0`, `frac_pair_ok`: `0.97112`.
- `f1_mapq20`: `0.975909`, `ap_mapq`: `0.970871`, `oracle_f1`: `0.979193`, `wrong_q30`: `1.225e-5` (7 errors among reads with `MAPQ >= 20`).
- `mapq255_fraction`: `0.0`, `n_dup_records`: `0`, `n_unknown_records`: `0`, `cigar_replay_n`: `1000`, `failed`: `False`.
- MAPQ bin breakdown: bin `0`: `24,172` (`17,126` errors, `0.7085`); `1-9`: `53` (`8` errors, `0.1509`); `10-19`: `3,990` (`132` errors, `0.0331`); `20-39`: `4,575` (`4` errors, `0.00087`); `40-59`: `567,210` (`3` errors, `5.29e-6`).
- Independent full-file validation of all `600,000` records in `bench/mini/final_t8.sam`: `600,000/600,000` passed flag, POS, CIGAR, clipping order, reference-bounds, oriented `SEQ`, and exact `NM:i:` checks.

### Minimizer window ablation on `../dev/mini` (8 threads, prior to 8-byte seed packing)

- `k=15, w=3`: `5.13 s`, `277,668 KiB`, `f1=0.971218`, `f1_mapq20=0.975911`, `ap_mapq=0.970877`, `wrong_q30=1.225e-5`.
- `k=15, w=5`: `4.52 s`, `207,476 KiB`, `f1=0.971212`, `f1_mapq20=0.975909`, `ap_mapq=0.970871`, `wrong_q30=1.225e-5`.
- `k=15, w=7`: `4.22 s`, `169,760 KiB`, `f1=0.971202`, `f1_mapq20=0.975911`, `ap_mapq=0.970860`, `wrong_q30=1.225e-5`.
- `k=15, w=10` (large-genome preset `> 250 Mbp`): `4.00 s`, `138,892 KiB`, `f1=0.971195`, `f1_mapq20=0.975913`, `ap_mapq=0.970853`, `wrong_q30=1.575e-5`.

Earlier iteration progression on `../dev/mini`: v0.1 (`k=13, w=3`, unoptimized DP) took `10.72 s` on a 2,000-pair smoke subset (`f1=0.969`); switching to `k=15, w=3` with zero-allocation trimming and chain-score pruning ran the full 300,000-pair dataset in `8.14 s` (8 threads); adding branch-light interior Gotoh DP, `band_w=10` Pass 1, and high-copy seed subsampling reduced this to `5.28 s`; selecting `k=15, w=5` with 8-byte packed seeds reached `4.53 s` and `172,532 KiB` peak RSS.

### Synthetic local validation suites (derived from `../dev/mini/ref.fa`, not supplied real datasets)

Generated by `bench/make_tests.py` and scored with `score.score_run` (8 threads):
- `bench/repeat_panel` (1 Mbp contig, 5,000 paired 150 bp Illumina reads across unique control, 2-copy exact 5 kb repeat, 5-copy 0.8%-diverged 2 kb repeat, and 300-copy exact 600 bp repeat; `7,200` eligible, `2,800` unresolved): `0.69 s`, `30,680 KiB`, `f1=0.9825`, `f1_mapq20=0.980603`, `ap_mapq=0.982140`, `wrong_q30=0.0`, `frac_pair_ok=0.9825`, `interior_recall_q20=0.898519`, `boundary_recall_q20=1.0`, `flank_recall_q20=1.0`, `control_recall_q20=1.0`, `unresolved_reported_q20=0.0`, `cigar_replay_n=1000`, `failed=False`.
- `bench/edge_cases` (single contig with IUPAC bases, plain uncompressed FASTQ, contig-edge reads, variable read lengths 50–250 bp, up to 6% divergence and 1–3 bp indels; `2,000` reads): `0.11 s`, `11,316 KiB`, `f1=0.996`, `f1_mapq20=0.994722`, `ap_mapq=0.99598`, `wrong_q30=0.0`, `frac_pair_ok=0.996`, `cigar_replay_n=1000`, `failed=False`.
- `bench/ont` (synthetic ONT, 2–12 kb, 8% error rate with 1–3 bp and occasional 10–40 bp indels, 10 kb exact duplicate; `500` eligible, `100` unresolved): `0.37 s`, `43,828 KiB`, `f1=1.0`, `f1_mapq20=0.998999`, `ap_mapq=1.0`, `wrong_q30=0.0`, `boundary_recall_q20=1.0`, `control_recall_q20=0.9975`, `unresolved_reported_q20=0.0`, `cigar_replay_n=600`, `failed=False`.
- `bench/hifi` (synthetic HiFi, 4–15 kb, 0.5% error rate with 1–2 bp and occasional 10–40 bp indels, 10 kb exact duplicate; `500` eligible, `100` unresolved): `0.16 s`, `42,060 KiB`, `f1=0.998`, `f1_mapq20=0.998999`, `ap_mapq=0.998`, `wrong_q30=0.0`, `boundary_recall_q20=1.0`, `control_recall_q20=0.9975`, `unresolved_reported_q20=0.0`, `cigar_replay_n=600`, `failed=False`.

Additional stress and robustness checks (8 threads):
- `bench/stress/scale_100m` (100 Mbp synthetic 4-contig reference, 10,000 paired 150 bp Illumina reads, `k=15, w=5`): `0.80 s`, `1,240,996 KiB` (`1.18 GiB` peak RSS; reduced from `1,438,428 KiB` after 8-byte seed packing).
- `bench/stress/hard_ont` (12% error 5–15 kb ONT reads, 500 bp deletion SV reads, all-N and tiny reads): `0.35 s`, `21,920 KiB`; `98/100` correct on 12% error reads, `20/20` correct on 500 bp deletion reads, all-N and tiny reads cleanly unmapped (`flag=4`).
- `bench/stress/weird_illumina` (all-N, tiny `< k`, lowercase, and boundary+300x-repeat pairs on an uncalibrated default insert model): `0.02 s`, `11,248 KiB`; all-N/tiny cleanly unmapped (`flag=77/141`), lowercase mate mapped at `MAPQ=60`, `200/200` boundary+300x reads correct (`100/200` at `MAPQ >= 20`; the interior mates scored `MAPQ=17` because adjacent 500 bp-spaced copies fell within the wide uncalibrated default insert window `[50, 1200]`).
- Concatenated multi-member gzip test (`bench/extra/m1`, invoked standalone from `/tmp` without prior `build.sh`): `f1=0.98`, `400/400` CIGAR replay OK, `failed=False`.
- Empty FASTQ test (`bench/extra/empty`): exited `0` with `19` valid header lines.

### Unmeasured quantities

- **Real ONT and HiFi datasets**: not measured because only Illumina paired-end development data (`../dev/mini`) was supplied in this session.
- **Mammalian-scale genomes (e.g., ~3.1 Gbp human reference) and real human repeat panels (Alu/LINE-1/centromeres)**: not measured due to time and lack of supplied large references; Phase 1 8-byte packed seeds and `k=15, w=10` (Illumina/ONT) / `k=19, w=19` (HiFi) are designed to fit well inside 64 GiB RAM.
- **Single-end Illumina, mixed-library multi-technology manifests, and GPU execution**: not measured and not declared in `tool.json`.
- **Compilation with `/usr/bin/g++`**: failed with `fatal error: algorithm: No such file or directory` because C++ standard library headers are provided only with `/opt/nbb-agent-env/bin/g++` in this environment.
- **Very long reads (> 50 kb) and multi-kilobase split/chimeric structural variants**: not measured.
- **Separate index-build-only vs mapping-only wall times on the final v0.1.0 build**: not separately measured; reported wall times are end-to-end.

## Limits

- Only Illumina paired-end development data (`../dev/mini`) was supplied; real ONT and HiFi error profiles (e.g., homopolymer runs, systematic methylation errors, chimeric reads) were not tested.
- Single-piece affine-gap Gotoh DP is used; very large indels (`|dr - dq| > 1500 bp` or gap spans `> 3000 bp`) in long reads are soft-clipped rather than spanned inside a single primary CIGAR.
- Reference total length uses 32-bit global coordinates (hard limit `4.29 Gbp`).
- High-copy repeat seeds beyond `occ_cap_2` (`1500` for Illumina, `2000` for ONT/HiFi) are not expanded; while unanchored reads are guarded by low MAPQ caps, extremely high-copy (>2000x) diverged families can still lose sensitivity relative to full-text FM-index search.
- Reads use uniform base scoring without Phred quality-score weighting in alignment or MAPQ calculation; instead, MAPQ relies on a library-wide empirical edit rate estimated from the first `2000` pairs.
- No mixed-library multi-technology execution profile is declared, and execution is CPU-only.
- Build requires a C++17 toolchain with libstdc++ headers (as provided at `/opt/nbb-agent-env/bin/g++`).
