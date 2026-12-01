# Changelog

All notable changes to this project will be documented in this file.

The format is based on Keep a Changelog, adapted to the current release flow of
`CIRI-toolkit`.

## [Unreleased]

### Changed
- All progress bars now compute their ETA from the whole-run average
  (`elapsed/pos × remaining`, shared `{avg_eta}` key in the new
  `src/progress.rs`) instead of indicatif's built-in 15-second-window EMA
  rate (2026-12-02 user decision). The EMA estimator decays toward ~0
  during tail stalls (straggler bin/locus with no increments for minutes),
  which rendered nonsense multi-year ETAs; the whole-run average freezes
  at a sane value instead. Progress bar template text and rendering are
  unchanged; display only, no output files affected.

## [0.3.2] - 2026-12-01

### Fixed
- Fixed the `--zarr` matrix store so standard zarr tooling can read it:
  chunks are now compressed with one-shot zstd frames that carry the
  content size (v0.3.1's streaming frames omitted it, so zarr-python /
  numcodecs failed to decode), and partial tail chunks are zero-padded to
  the full declared chunk length as Zarr v2 requires. Stores written by
  v0.3.1 need to be regenerated with v0.3.2.

### Added
- `ciri-assemble` now writes `<prefix>.log`: every INFO line (parameter
  header through Total runtime) mirrors from stderr into the log file
  (truncated per run; progress bars stay stderr-only), so long cohort runs
  leave a durable record without re-capturing terminal output.

### Changed
- The per-bin >=10s EM timing log moved behind `CIRI_PROFILE_COHORT_EM=1`:
  at cohort scale most bins exceed the threshold and logging every
  completion was noise; the log remains available for tail-straggler
  diagnosis.
- `scripts/ciri_matrix_zarr_load.py` (analysis loader, decision recorded
  2026-12-01) replaces `scripts/ciri_matrix_zarr_check.py`: a
  `CircMatrixStore` wrapper that applies the absent-cell semantics
  (bsj/ratio fill 0; usage densifies with NaN for unmeasured samples while
  stored 0.0 stays distinct), plus detection counts, locus totals and a
  store summary.

## [0.3.1] - 2026-12-01

### Added
- Added `ciri-assemble --zarr`: the cohort bsj/ratio/usage matrices are written
  as one chunked Zarr v2 store (`<prefix>.matrix.zarr`, scipy-style CSR arrays,
  zstd-compressed) with three feature tables (`circRNA.tsv`, `isoforms.tsv`
  with UCSC-style `exon_lens`/`intron_lens` columns, `samples.tsv`), replacing
  the dense `<prefix>.bsj.tsv` / `<prefix>.ratio.tsv` /
  `<prefix>.isoforms.usage.tsv` triplet for large cohorts. The README
  documents the store layout, absent-cell semantics, and a zarr + scipy
  reading example.
- Added `scripts/ciri_matrix_zarr_check.py` to expand and diff a matrix store
  against the TSV writers.
- Added a `strand={+|-}` field to the `isoforms.all.fa` and
  `isoforms.mature.fa` FASTA headers, right after `circRNA_id`.

### Changed
- Cohort usage entries now store measured samples only (a
  `(sample index, usage row)` pair per measured sample) instead of a dense
  `Option<Vec<f64>>` slot per locus x sample. 883-sample peak RSS dropped
  24.13GB -> 12.41GB (-48.5%) and the phase-3 core dump at 5000-sample scale
  is resolved; all outputs stay byte-identical.
- The post-EM output stages are no longer silent: the isoform record sort
  degrades to an O(n) ordered check, locus BSJ read totals use one sequential
  scan per sample, `usage.tsv` and the GTF format in bounded rayon windows
  with progress bars, and every writer stage logs an INFO line. 883-sample
  wall time dropped 111.5s -> 93.3s (-16%) with byte-identical outputs.
- The evidence-spill progress bar advances per sample instead of once per
  bucket, so the bar and its ETA track the spill work while the bucket tmp
  files grow instead of freezing for an entire bucket (~182 samples).
- Shortened the `--zarr` help text to the one-line copy.
- Multi-gene gene-info semantics for circRNAs whose BSJ spans adjacent
  genes: `source_gene_id` / `gene_name` / `gene_type` in `isoforms.gtf` and
  the `--zarr` feature tables now list ALL overlapping same-strand genes in
  genomic order (comma-separated; antisense loci list the opposite-strand
  overlaps) instead of CIRI3's single-hostgene-or-NA. `circ_type`
  classification is unchanged and the `.out` file keeps the Java hostgene
  semantics. 883-sample run: 141,726/725,869 loci (19.5%) gained gene
  fields (101,110 multi-gene lists, 25,502 NA backfills), zero circ_type
  changes, all other outputs byte-identical.
- Parallelized per-locus EM assembly inside each cohort evidence bin: a
  single heavy bin no longer runs its entire locus loop on one thread at the
  phase tail (5086-sample report), and a >=10s per-bin timing log identifies
  tail-straggler bins. `isoforms.all.fa` now reuses the parallel FASTA
  writer (11s -> 2s at 883 samples); 883 outputs byte-identical, total wall
  time 93.0s -> 83.6s.

### Docs
- Repointed benchmark fixture and CIRI3 parity archive paths from the
  dissolved `02.CIRI4` workspace to `01_CIRI-toolkit/02_Analysis`.
- README: added the `--zarr` usage and reading guide, updated the FASTA
  header field list, and demoted the `.gtf` Outputs heading.
- AGENTS.md: the ciri-assemble output list now documents the `--zarr`
  matrix store.
- AGENTS.md: version bumps must now summarize the accumulated changes in
  this changelog and roll `[Unreleased]` into the version section.

## [0.3.0] - 2026-12-01

### Added
- Added multi-sample circRNA integration: `ciri-merge` builds the shared BSJ
  catalog, `ciri --2nd-pass --circ` recounts every sample against it, and
  `ciri-assemble` co-assembles full-length isoforms with pseudo-all candidate
  enumeration plus capture-corrected EM usage quantification
  (`isoforms.usage.tsv`, `switching.tsv`, BSJ/ratio matrices, integrated
  GTF/FASTA outputs, and a BSJ-only `bedpe` review track).
- Added `ciri-simulator --ciri-long` mode to simulate reads from a reference
  circRNA GTF (CIRI-long collapse output converts via
  `scripts/collapse_info_to_circ_gtf.py`), including per-locus usage controls
  for isoform-imbalance fixtures.
- Added thread control (`-t`) to `ciri-assemble`.
- Added mate-level BSJ evidence columns to `<prefix>.bsj1`, `<prefix>.bsj2`,
  and the final `<prefix>.bsj` (`mate_label`, `priority`), plus `priority=0`
  rows preserving non-Summary R1/R2 mate evidence for downstream internal
  splice-site reconstruction.
- Added automated Linux x86-64 static binary releases: pushing a `v*` tag
  builds musl-linked binaries and publishes them with a SHA-256 checksum;
  `workflow_dispatch` supports build-only dry runs.

### Changed
- Unified single-sample and cohort isoform assembly on the pseudo-all + EM
  pipeline: `isoforms.gtf` uses a gene/transcript hierarchy, `all.fa` /
  `mature.fa` split by expression and the maturity ladder, and candidates are
  ranked by EM abundance.
- Reworked the isoform evidence contract: an 8-tier reliability ladder with
  best-isoform locus level, per-exon evidence rows (`exon_class`,
  `exon_reads`, `exon_cov`, `exon_boundary`), anchor-to-anchor pad extension
  with covered-bases EM lengths and tiling tolerance, and removal of the
  `ambiguous_exon` / `unconfident_long_exon` evidence suffixes.
- Cohort EM runs BSJ-parallel with the NA usage contract: samples without BSJ
  observations stay NA (not measured) instead of leaking the EM uniform
  prior into the usage matrix.
- Added batch memory optimizations for the cohort pipeline: detection-based
  exon coverage, binned evidence spill into bounded bucket tmp files, and
  ordered parallel matrix/GTF/FASTA writers. 883-sample cohort assembly
  improved from 519.7s to 284.0s wall (-45%) and 43.76GB to 31.17GB peak RSS.
- Changed Summary input handling to read `<prefix>.bsj1`/`.bsj2` directly
  while consuming only `priority=1` rows, preserving CIRI3-compatible `.out`
  behavior; final `.bsj` generation sorts the combined mate-level rows by
  read id, mate label, priority, and scan stage.
- Removed the extra display-only `.scan1.tmp`, `.scan2.tmp`, and `.bsj.raw.tmp`
  pipeline from the main run path.
- Optimized Smith-Waterman local alignment (flat buffer reuse, single-pass
  `aligned_len`, no traceback strings; ~30% shard_work reduction) and linear11
  window matching (backward scan + early exit; ~50% shard_work reduction).
- Optimized the segment sidecar write path (4MB BufWriter, no full-sequence
  lowercase copy, direct writer output).
- Restructured the README installation section: prebuilt Linux x86-64 static
  binaries are summarized in one paragraph, and Docker packaging details
  moved to `docker/README.md`, tracked on `dev` together with the Dockerfile
  and `.dockerignore`.

### Verified
- Verified `tests/chr1` BAM and SAM runs against Java CIRI3 with zero
  circRNA/read/read-assignment/FSJ differences using
  `scripts/ciri_result_diff.py`.
- Verified the 883-sample circAtlas hg38 cohort end to end (two-pass scan +
  assemble) and the CIRI-long reference run; the batch memory work kept the
  BSJ matrices byte-identical.

### Notes
- The experimental STAR-assisted mode moved to the dedicated `star` branch
  and is excluded from this release.
- `tests/chr1` remains fully aligned at circ/read/read-assignment/FSJ levels.

## [0.1.1] - 2026-03-24

### Added
- Added `scripts/ciri_result_diff.py` FSJ parity reporting for shared circRNAs.
- Added `<prefix>.log` as a first-class pipeline output so stage summaries and
  runtime information are preserved outside the terminal session.
- Added CLI `--debug <read_id_list>` to trace selected reads through the
  pipeline and write the detailed trace to `<prefix>.debug.log`.
- Added CLI `--perf` to emit Scan1/Scan2 profiling summaries to
  `<prefix>.perf.log`.
- Added source labels to the final `<prefix>.bsj` output so each BSJ-supporting
  read records whether it was emitted by `scan1` or `scan2`.

### Changed
- Normalized output naming around one prefix:
  - final result: `<prefix>.out`
  - final BSJ reads: `<prefix>.bsj`
  - intermediate Scan1 output: `<prefix>.bsj1`
  - shard-local temp files: `<prefix>.bsj1.part_0001.tmp`,
    `<prefix>.bsj2.part_0001.tmp`, `<prefix>.fsj.part_0001.tmp`
- Removed the final `.fsj` output file. FSJ counts remain available in the
  final `.out`, while shard-local FSJ spill files are still used internally and
  cleaned up automatically.
- Expanded runtime logging with stage summaries:
  - Scan1 mapped reads and BSJ1 reads
  - Scan2 rescued BSJ2 reads
  - final circRNA count, final BSJ read count, and total runtime
- Increased comment coverage around the parity-sensitive Scan2/FSJ path and the
  output/logging conventions that were established through repeated validation.
- Updated final circRNA sorting so canonical `chr*` chromosomes are emitted
  before scaffold/contig names such as `GL*` and `KI*`.
- Refined Scan2 BAM parity with Java CIRI3:
  - aligned FSJ bucket-gating with Java `GetFSJClass.getFSJ(...)`
  - aligned BAM mate-run overwrite semantics for per-mate alignment groups
  - aligned Scan2 representative-sequence overwrite behavior with Java
- Updated project documentation to use the verified hg38 whole-genome parity
  baseline:
  - FASTA: `/data/public/database/gencode/hg38/_BWAindex/hg38.fa`
  - GTF: `/data/public/database/gencode/hg38/gencode.v44.annotation.gtf`

### Fixed
- Fixed Scan2 FSJ counting drift on whole-genome BAM inputs. With the verified
  hg38 FASTA/GTF pairing, shared-circ `#non_junction_reads` now match Java
  exactly (`fsj_diff=0` in `scripts/ciri_result_diff.py`).
- Fixed Scan2 whole-genome parity regressions caused by BAM mate-switch handling
  within supplementary-heavy read groups.
- Fixed documentation drift so debugging, parity checking, and release-state
  notes reflect the current code and validation results.

### Notes
- `tests/chr1` remains fully aligned at circ/read/read-assignment/FSJ levels.
- Whole-genome hg38 validation now reaches full FSJ parity and near-complete
  circ/read parity; the remaining tiny set of family-level residual cases has
  been manually reviewed and judged to be more reasonable on the Rust side than
  on the Java side.
