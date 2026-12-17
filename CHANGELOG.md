# Changelog

All notable changes to this project will be documented in this file.

The format is based on Keep a Changelog, adapted to the current release flow of
`CIRI-toolkit`.

## [Unreleased]

## [0.4.0] - 2026-12-17

### Upgrade Notes
- Regenerate the per-sample sidecars with this version before running
  `ciri --continue` or `ciri-assemble`: `.segments.non_bsj` files that
  predate the read-group line protocol are rejected, and truncated or unknown
  `.segments` rows, corrupt `#junction_reads` cells and `bsj` rows missing
  from the `.out` catalog now fail with a located error instead of being
  skipped silently.
- The row order of `.out`, `ciri-merge` BED6, `.bedpe`, `.isoforms.*`, the
  cohort matrices and `.switching.tsv` changes on multi-chromosome inputs:
  `chrX`/`chrY` now follow `chrM`/`chrUn_*` (natural chromosome order). Tools
  that diff new outputs against 0.3.x must sort both sides first.
- GTF and `.bedpe` no longer emit prior-only records (`bsj_reads=0`
  transcripts, `score=0` loci); `ciri` now rejects coordinate-sorted BAM/SAM
  with an error instead of reporting near-zero BSJ calls.

### Changed
- `ciri-assemble` cohort text readers (phase-1 `.out` passes A/C and the
  phase-2 per-sample `.segments` read) now use a 1 MiB `BufReader` instead
  of the 8 KiB default. Only the fill size changes (`BufRead::lines` output
  is independent of it): circAtlas 883 `-t 1/8/16` outputs stay
  byte-identical (87 files incl. the `.zarr` matrices), wall is unchanged
  on page cache and RSS grows by at most +28 MiB at `-t 28`. On the LeoFS
  cluster the phase-2 read syscall rate drops ~100x (40,000/s -> 300/s)
  but phase-2 wall is unchanged: the busy segment is bound by the LeoFS
  aggregate read bandwidth (~320 MiB/s), not by syscall count.
- `ciri-assemble` phase 1 now reads the per-sample `.out` tables in
  parallel: pass A (cohort union + per-id BSJ read sums) folds
  order-preserving sample chunks serially inside each task and merges
  chunks in chunk order after an order-preserving rayon collect, so the
  first-sample-wins union and the integer read sums are bit-identical to
  the former serial loop; pass C (per-sample columnar values) is a
  sample-parallel indexed collect. Phase 2 evidence spilling routes each
  sample's evidence keys by catalog rank (`CohortBinLayout::rank_by_circ`)
  instead of probing every catalog locus per sample (~15.8G empty probes
  on the 5086-sample x 3.1M-locus cohort) and emits byte-identical spill
  frames. LOG INFO / progress text is unchanged. circAtlas 883 A/B against
  the pre-change baseline: `-t 16` 46.17s -> 36.21s, `-t 8` 62.55s ->
  47.97s, `-t 1` 227.62s -> 196.73s with byte-identical outputs (including
  the `.zarr` matrices); peak RSS +223 / +220 / +71 MiB from one wave of
  pass-A local maps. On the 5086-sample cluster (`-t 28 --zarr`, default
  reorder budget, combined with the phase-3 fixes below): phase 1
  282-311s -> 77s, phase 2 397-409s -> 348s, phase 3 858s -> 389s, total
  1629.8s -> 887.0s with identical output counts.
- `ciri-assemble` phase 3 now builds one `MajorSpanIndex` per circRNA locus
  for major-isoform assembly instead of re-collecting and re-sorting the full
  span-support list for every exon of every candidate chain, and assembles the
  pseudo-all candidate chains on the rayon pool (order-preserving collect plus
  serial first-chain-wins dedup). The cohort EM loop memoizes per-sample EM by
  compatibility-class key (identical class count vectors collapse to one EM
  run, executed on the rayon pool) and hoists the capture probability vector
  to once per locus. Both changes target the single-locus phase-3 stragglers
  observed on the 5086-sample cluster run (single-core assembly ≈220 s and EM
  ≈210 s per dense locus); outputs stay byte-identical for every thread count
  (circAtlas 883 `-t 1/8/16` A/B against the pre-change baseline, including
  the `.zarr` matrices), verified by slice-based reference property tests
  (`f64::to_bits` comparisons over 3000 randomized span sets with directed
  gap/adjacency/nesting counterexamples) and an `em_assign` ==
  `em_assign_classes` bit-level property test. On the 5086-sample cluster,
  phase 3 dropped from 858s to 389s (predicted 400-500s).
- The per-sample EM compatibility pass in `ciri-assemble` phase 3 now builds
  locus-level bitmasks instead of rescanning every candidate's `BTreeSet` of
  splice edges and observation spans per read pair (≈90% of the 5086-sample
  cluster phase-3 straggler hotspots on dense loci). The compatibility class
  map, unassigned counts, and the EM iteration loop are unchanged: a
  deterministic property test (≥ 2000 randomized loci against the preserved
  reference predicate, plus directed outside-universe and anchor-boundary
  cases) and circAtlas 883 A/B runs at `-t 16` / `-t 1` confirm byte-identical
  outputs including the `.zarr` matrices.
- `ciri-assemble` phase 3 batch dispatch is now gated by absolute budget
  bounds instead of the writer's written prefix: `CIRI_COHORT_REORDER_BINS`
  (default 64 bins per thread) caps dispatched-but-unwritten bins and
  `CIRI_COHORT_REORDER_BYTES` (default `threads x 32 MiB`) caps
  dispatched-but-unwritten rendered text. The byte budget is billed in
  three stages - reserved at dispatch with a per-bin estimate, settled to
  the exact rendered bytes at send, released after a successful write - so
  the initial batch burst is bounded from the first bin instead of only
  refusing later batches. A slow bin no longer freezes batch dispatch
  (straggler head-of-line blocking observed on the 5086-sample cluster
  run, 1.24 of 28 cores sampled running on average). Invalid env values
  fail fast at startup with a clear error, and budgets below one dispatch
  window clamp up to the window size (block-aligned batches cannot express
  smaller bounds). Outputs stay byte-identical for every thread count and
  budget (circAtlas 883 A/B, `-t 1/8/16`, 128 MiB / 512 MiB / 2 GiB budget
  sweep plus a tiny-budget run).

- `ciri-assemble` phase 3 scheduler (`src/ciri_as.rs`): replaced the
  two-window `rayon::join` pipeline with flat scheduling into the rayon pool,
  a bounded ordered reorder buffer in front of the unchanged serial sink, and
  block-local bit-reversal dispatch to spread adjacent heavy bins. A batch
  dispatch gate keeps `dispatched - written <= 2 * window_bins`, so buffered
  bins hold rendered text only and peak RSS stays at the former level. Any
  bin error surfaces in output order regardless of completion order, and
  outputs are byte-identical at every thread count (`-t 1` / `-t 8` / `-t 16`
  verified). On circAtlas 883 `--zarr` (`-t 16`), wall time dropped
  59.17s → 55.00s with peak RSS unchanged (6.14 → 6.12 GiB); the
  5086-sample source-machine retest (2026-12-16, node12) measured phase 3 at
  3298 s versus 3739 s before this change; together with the dispatch-gate and
  straggler fixes listed below, the final 5086-sample run finishes phase 3 in
  389 s and the whole job in 887.0 s (see `docs/03` "B 去 barrier 落地
  （2026-12-15）" and the source-machine table in `docs/01`).
- `ciri` Scan1 BAM mmap eviction (`src/scan1.rs`): `scan1_eviction_threshold`
  now shares Scan2's `(mem_limit / 8).clamp(8 MiB, 64 MiB)` budget instead of a
  hard-coded 64 MiB threshold, uses underflow-safe offset tracking, hardens
  `advise_dontneed_aligned` bounds, and runs a tail `MADV_DONTNEED` flush over
  each shard's decoded compressed range before `writer.flush()`. On the 24G
  mm10 fixture (`-t 16`), Scan1 peak RSS dropped from 21.21 GiB to 3.92 GiB
  (−81.5%) and overall peak RSS dropped from 21.21 GiB to 4.97 GiB; on the
  73 GiB hg38 RNA015434 BAM, Scan1 dropped from 4.95 GiB (knife-edge) to
  4.27 GiB (deterministic). Outputs remain byte-identical, with 100% 4-layer
  Java parity on `chr1`.
- `ciri-assemble` phase 2 sample spill bucketing (`src/ciri_as.rs`): replaced
  equal-sample-count slicing with `partition_cohort_spill_buckets` (an
  order-preserving contiguous minimax partition in `u128` arithmetic weighted
  by per-sample `.segments` byte size), keeping `n_buckets <= min(threads,
  samples)` and global sample order unchanged. On the 883-sample circAtlas
  cohort (`-t 16`), the heaviest bucket shrank from 2,704.9 MiB (4.12× mean) to
  790.3 MiB (≤1.21×), phase 2 runtime halved (`39–40s → 18–19s`, mean CPU
  `434% → 959–1001%`), total wall time dropped from `78.9s → 61.3s` (`--zarr`,
  −22.3%) and `78.4s → 57.3s` (TSV, −26.9%) with a ~0.55 GiB parallel-working-set
  RSS increase (`5.64 → 6.19 GiB` / `5.44 → 6.00 GiB`), and all `--zarr` and
  TSV outputs remain byte-identical.
- `ciri-assemble` phase 3 (isoform calling → EM → output) now streams every
  output per evidence bin through a two-window pipeline, and evidence bins
  are laid out by a 64 MiB per-bin byte budget estimated from the catalog
  (`cohort_locus_estimated_bytes`), independent of `-t`; the bin count is
  capped at 16,384 so the per-sample spill footer stays ≤0.65 GiB at 5000
  samples. Resident memory is bounded by `threads × 64 MiB` bin working
  sets plus the rendered text of two windows and the cohort catalog; cohort-level
  `circ_infos` / `circ_lookup` / `sample_assemblies` are dropped before
  phase 3. Outputs are byte-identical to the previous release (chr1
  two-sample A/B, TSV/zarr × `-t 1/16`, n=1; and circAtlas 883-sample A/B at
  `-t 16`, where `--zarr` peak RSS dropped from 11.31 GiB to 5.58 GiB (−50.6%)
  and wall time went from 78.9s to 78.2s).
- `ciri-assemble` dense TSV matrix writers (`bsj.tsv` / `ratio.tsv`) now
  stream via a ~32 MiB double-buffered parallel window
  (`write_cohort_locus_tsv_matrix_staged`, ~64 MiB formatted-text cap) with
  per-chunk `partition_point` linear cursors and zero-allocation default
  cells instead of collecting the entire formatted table into a `Vec<String>`.
  On the 883-sample circAtlas cohort (`-t 16`), TSV peak RSS dropped from
  12.31 GiB to 5.57 GiB (−54.8%, matching `--zarr`), wall time improved from
  82.8s to 77.8s, and all 8 outputs remain byte-identical.
- Atomic temp+rename output staging (`utils::{StagedOutputFile, StagedPath,
  StagedOutputDir}`): all formal outputs across `ciri` (`.out`, `.bsj`,
  `.bedpe`, `.segments`, `.segments.bam` + `.bai` via
  `StagedPath::for_external_output` published together only after `samtools
  index` succeeds, and the five isoform outputs in full / `--continue` runs),
  `ciri-merge` (BED6 catalog), and `ciri-assemble` (TSV outputs, streamed
  isoform outputs, and the entire `--zarr` store directory) now write to
  sibling `<final>.tmp.<pid>.<seq>` paths and publish via `rename()` only
  after flushing and closing cleanly (existing `--zarr` stores swap through a
  transient `<store>.old.<pid>.<seq>` backup with rollback on error; `.log`
  remains direct-written to preserve failure diagnostics). Aborted runs
  automatically delete all staged temps and phase-2 spill shards (unless
  `CIRI_KEEP_SPILL` is enabled) and preserve prior completed outputs intact.
- `ciri-assemble` phase 2 evidence spill now omits all-empty per-locus
  `SpillCircEvidence` records (`SpillCircEvidence::is_empty()` /
  `encode_spill_section_into`), relying on `run_cohort_bin` to fill absent
  entries with empty evidence (NA semantics). On the 883-sample circAtlas
  cohort (`-t 16`, `CIRI_KEEP_SPILL=1`), omitting empty per-locus records
  dropped spill disk usage from 18.66 GiB to 4.35 GiB (−76.7%, 4.29× smaller)
  with byte-identical outputs.
- `ciri-assemble` phase 2/3 evidence spill now compresses non-empty sections
  with reusable per-worker `zstd` level 1 contexts (falling back to raw bytes
  for payloads under 128 B or when compression would not shrink the frame),
  encodes empty `(sample, bin)` slots via a `u64::MAX` footer sentinel to skip
  both empty disk frames and phase-3 `pread` syscalls, validates the spill
  file magic on open, and reuses per-bin decompression buffers dropped before
  EM runs. On the 883-sample circAtlas cohort (`-t 16 --zarr`), spill disk
  usage dropped further from 4.35 GiB to 0.90 GiB (−79.2%, 4.81×; 20.6× below
  the original 18.66 GiB), filesystem outputs dropped 37.9% (`19.07M →
  11.84M`), system time dropped 23.9% (`8.99s → 6.84s`), wall time (`77.5s →
  78.4s`) and peak RSS (`5.60 GiB`) stayed flat, and all text/FASTA outputs
  plus `merged.matrix.zarr/` remained byte-identical.
- `ciri-assemble` LOG INFO (user-visible, confirmed 2026-12-14): the six
  `Writing isoforms.gtf/bedpe/all.fa/mature.fa/usage.tsv/switching.tsv...`
  lines and their per-output progress bars are replaced by one
  `Streaming isoform outputs (gtf/bedpe/fasta/usage/switching)...` line and
  one progress bar; `Summarizing locus BSJ reads...` now precedes
  `Calling circRNA isoforms from N evidence bins...`; `--zarr` no longer
  logs `Writing circRNA isoform table...` (the table is streamed with the
  CSR arrays) and logs `Writing circRNA locus table...` after the EM
  summary.
- The single-sample isoform stage (`ciri` / `--continue`) and
  `ciri-assemble` now share one core path (evidence collection, candidate
  enumeration, `assemble_cohort_locus` pseudo-all + EM, and output
  formatters); the single sample is the n=1 instance of the cohort protocol.
  `AsConfig::input_path` was removed and the Scan1/Scan2 sidecars are the
  only evidence source for the segments stage (a missing sidecar is an
  error instead of a silent BAM rescan).
- Input contracts tightened with located errors: `#junction_reads` in
  sample `.out` files is parsed strictly as an unsigned integer (a corrupt
  cell no longer silently becomes 0); `.segments` data rows read by
  `--continue` and `ciri-assemble` now reject truncated rows, unknown
  `type` tags, unparseable `start`/`end` coordinates, and `bsj` rows whose
  `circ_id` is absent from the companion `.out` catalog instead of silently
  skipping them; and `.segments.non_bsj` sidecars that
  predate the read-group line protocol are rejected instead of loaded by
  the removed legacy one-alignment-per-line parser. Regenerate sidecars with
  the current binary before `--continue` / `ciri-assemble`.
- Run logs: the process-wide `cohort_log_*` statics are replaced by
  `run_log::CohortLogger`, created by the CLI and passed into the library
  stage; `log_info` formatting is shared via `run_log::format_info_line`.
- `CIRI_*` boolean environment switches are parsed once per process via
  `runtime::env_flag` + `OnceLock` (unset, empty, or `0`/`false`/`off`/`no`,
  case-insensitive and trimmed = off; any other non-empty value = on).
  `CIRI_KEEP_SPILL=0` / `false` now deletes spill files like an unset variable;
  `CIRI_TRACE_READS` is parsed once into a set, so the per-read-group trace
  check no longer takes the environment lock.
- GTF and `--zarr` `isoforms.tsv` `weakness` and `weight` are no longer
  overwritten by EM expected reads (user contract, 2026-12-13). They stay
  graph-structure audit metrics from edge support (`weakness` = minimum
  effective edge weight on the selected path, `weight` = sum of effective
  edge weights); EM abundance is reported through `bsj_reads` only. This
  applies to single-sample and cohort writers alike.
- Cargo metadata (`repository`, `homepage`) now points to
  `https://github.com/Kevinzjy/CIRI-toolkit`; `bioinfo.ioz.ac.cn` is no
  longer referenced as the project home.
- All progress bars now compute their ETA from the whole-run average
  (`elapsed/pos × remaining`, shared `{avg_eta}` key in the new
  `src/progress.rs`) instead of indicatif's built-in 15-second-window EMA
  rate (2026-12-02 user decision). The EMA estimator decays toward ~0
  during tail stalls (straggler bin/locus with no increments for minutes),
  which rendered nonsense multi-year ETAs; the whole-run average freezes
  at a sane value instead. Progress bar template text and rendering are
  unchanged; display only, no output files affected.

### Fixed
- `scripts/ciri_em_eval.py` now reads the current 3-column
  `<prefix>.isoforms.usage.tsv` contract and takes per-isoform expected BSJ
  reads from each GTF `transcript` row's `bsj_reads` attribute (ignoring
  locus-level `circRNA` rows), while keeping automatic fallback to legacy
  `<prefix>.em_usage.tsv`. It skips `NA` usage entries, reports unavailable
  uncorrected L1 (`--` / `n/a`) when matched expected mass sums to zero instead
  of inventing an all-zero distribution, and prints the active expected-reads
  source in its summary. It also accepts simulator truth tables again: their
  isoform IDs are `isoform1`, `isoform2`, ... without the CIRI `<circ>.isoN`
  suffix, and the 3-column rewrite unconditionally took `rsplit('.', 1)[1]`,
  which raised `IndexError` on the first exon-chain row of every simulator
  truth file. Two-sample simulator check: sample1 L1 EM 0.054 / uncorrected
  0.066, major recovery 2,079/2,401; sample2 L1 EM 0.053 / 0.066, major
  recovery 2,102/2,413 (same order as the 24G reference in `docs/09`).
- `ciri` now rejects coordinate-sorted input at the header check instead of
  silently losing nearly all BSJ calls: a BAM whose `@HD` has
  `SO:coordinate`, or a SAM with `@HD ... SO:coordinate`, fails with
  `Coordinate-sorted BAM/SAM detected. CIRI-toolkit requires Name-sorted or
  Unsorted BAM/SAM. Please use 'samtools sort -n' first.` Only `@HD` lines are
  inspected, so `SO:coordinate` text inside `@PG`/`@CO` records is ignored,
  and headers without `SO` (raw `bwa mem` output) are still accepted.
- Chromosome ordering no longer hard-codes ranks for `X`, `Y`, `M`, and
  `MT`. `ciri-merge`, `ciri-assemble`, and Summary now share one comparator
  (`utils::compare_human_chrom`) with human-readable natural order:
  digit-led names first (`chr2` < `chr10`, `chr1` and `1` in the same
  numeric block), then `chr*` letter-led contigs in natural text order
  (`chrM` < `chrMT` < `chrUn_...` < `chrX` < `chrY`), then unprefixed
  scaffolds; numeric suffixes compare naturally (`GL000009.2` <
  `GL000009.10`). The previous keys mapped `chr23`/`chrX` and
  `chr25`/`chrMT` to the same rank (an ordering collision). **Output
  impact:** on multi-chromosome inputs the row order of `.out`, `ciri-merge`
  BED6, `.bedpe`, `.isoforms.*`, cohort matrices, and `.switching.tsv`
  changes (`chrX`/`chrY` now follow `chrM`/`chrUn_*`); `.bsj` (sorted by
  read ID) and single-chromosome outputs are byte-identical.
- Cohort isoform switching: the EM major `argmax` no longer stays flagged
  as tied when an early equality at the old maximum is followed by a
  strictly larger usage value; such loci now report the clear major instead
  of an ambiguous call.
- EM usage: a locus with no compatible equivalence class (no BSJ
  observations, or every observation incompatible with the candidate set)
  now reports all-zero usage and expected reads instead of leaking the
  uniform initialization prior as expression. The same zeroing applies
  when every capture probability is zero.
- Progress bar counts now match their lengths: the cohort GTF writer
  advances by the number of isoform records in each formatted chunk
  (previously each chunk advanced only by its first locus's record count),
  and the `--zarr` usage CSR writer advances per candidate row (previously
  it never advanced and stayed stuck at `0/N` until completion).
- `tests/01_pipeline.sh` runs its BWA-MEM and minibwa alignment steps again:
  both `bwa mem` / `minibwa map` lines had been left commented out by a
  local debugging commit, so a fresh checkout of `dev` failed at the first
  `ciri` call with a missing BAM (the v0.3.2 tag does not ship `tests/` and
  was unaffected; the script is byte-identical to the released
  `test_data.tar.gz` copy again).
- Isoform outputs no longer carry negative zeros. `Iterator::sum` on an
  empty iterator folds from `-0.0`, so every isoform without internal edge
  support (all single-exon isoforms) printed `weight "-0.000"` in the GTF and
  the `--zarr` `isoforms.tsv`, and every exon without an overlapping read
  span printed `exon_reads "-0.0"` (already present in v0.3.2). Both sums now
  start from `+0.0` (`sum_nonneg_f64`); non-zero values are bit-identical and
  all other output files are unchanged. circAtlas 883: 311,271 transcripts
  in the GTF and 90,246 exon rows were affected; simulator two-sample check:
  normalizing `-0.0` in the previous GTF reproduces the new one exactly.

### Added
- Slow-locus phase-3 profiling for `ciri-assemble`: with
  `CIRI_PROFILE_COHORT_EM=1` set, phase 3 emits one
  `Building isoforms : slow locus ...` timing log line per over-threshold
  locus, split into assemble (pseudo-all candidate selection) / em
  (candidate build + per-sample EM loop) / other. The threshold
  `CIRI_PROFILE_COHORT_LOCUS_SEC` defaults to 1.0s (sub-second values such
  as 0.05 are handy for 883-sample triage), and invalid or negative values
  fail fast at startup. With the switch off, timing and logging are fully
  disabled (zero overhead). circAtlas 883 A/B: outputs are byte-identical
  with profiling on and off (including `.matrix.zarr`), and `.log` gains
  no new lines.
- Docker profiling build and diagnostic scripts: `docker/Dockerfile` gains
  `ARG SYMBOLS` (`SYMBOLS=1` keeps `.symtab` + the DWARF line table and
  skips stripping so perf report/annotate resolve names and file:line; the
  default stripped release behavior is unchanged), and `docker/Makefile`
  gains an `export-symbols` target (builds the
  `ciri-toolkit-builder:musl-symbols` image and extracts to `dist/symbols/`);
  `scripts/ciri_symbolize_stripped.py` (offline symbolization of stripped
  PIE binaries via .eh_frame FDE ranges + .data.rel.ro relocations, static
  string/Location hints only) and `scripts/ciri_cluster_probe.sh`
  (parameterized on-node evidence collection: binary + BuildID, env flags,
  per-bin log stats, thread sampling, pidstat, perf flat/dwarf, gdb/eu-stack
  backtraces, tgz bundle) are promoted from the temporary diagnosis
  directory into `scripts/`.
- `tests/cohort_contract.rs`: black-box output-contract tests that drive
  the built `ciri-assemble` and `ciri --continue` binaries on a generated
  cohort. They pin thread-count independence (TSV and zarr), `--zarr`
  carrying every TSV matrix cell and declaring its schema, a one-sample
  cohort reproducing single-sample `--continue` byte for byte, LOG INFO
  summary counts matching the written files, and failed-rerun output
  preservation without leftover temp files.
- `--zarr` stores now declare `"schema": "ciri.matrix"` and an integer
  `"schema_version"` in `.zattrs` (`MATRIX_SCHEMA` / `MATRIX_SCHEMA_VERSION`
  in `src/matrix_zarr.rs`). `scripts/ciri_matrix_zarr_load.py` validates
  both before reading any array and exits with code 2 and an explicit
  message on a mismatch. The integer only moves on reader-breaking changes.

### Docs
- Recorded the 2026-12-03 minibwa FSJ / junction-ratio attribution audit
  as the rationale for keeping BWA as the default mapper (`docs/09`
  aligner-comparison section, `docs/01` dev-status entry): FSJ pair-level
  strict precision parity (bwa 0.9896 vs minibwa 0.9900 on the skew70
  24G fixture), ratio error dominated by the shared FSJ-span denominator
  methodology (95-96% of MSE for both aligners), and minibwa's real gap
  remains BSJ read-layer precision (0.928 vs 0.962) that does not distort
  per-locus ratio counts. The completed minibwa FSJ pair dump and audit /
  decomposition reports are archived under the skew70 fixture
  `aligner_compare/fsj_dump/`.
- Synced internal docs with the current implementation: `docs/01`
  (pseudo-all + EM output contract, 18-column `isoforms.tsv`, zarr loader
  vs. retired audit script, performance status, 2026-12-13 change record),
  `docs/07` / `docs/08` (`weakness`/`weight` contract, detection-based
  `score`, chromosome ordering), `docs/00` (maintenance rules for the
  shared chromosome comparator, coordinate-sorted input rejection, and the
  audit-field contract), `docs/02` (header-level coordinate-sort error),
  and `docs/03` (progress-bar counting rule).
- Restructured and slimmed `AGENTS.md`: synced current stage (5086-sample
  benchmark completed, next stage focused on design/scalability), removed
  stale dated stage blocks and duplicated metrics, migrated benchmark
  directory/safety rules to `docs/09`, `01_develop` / `CIRI_KEEP_SPILL`
  notes to `docs/02`, and consolidated the authoritative output list and
  `AGENTS.md` vs. `docs/` boundary in `docs/00`.
- Synced `README.md` (`weight`/`weakness` GTF attribute contract, `merged.log`
  in `ciri-assemble` outputs, and `.zattrs` `schema`/`schema_version` loader
  validation) and internal docs (`docs/00`, `docs/01`, `docs/03`, `docs/07`,
  `AGENTS.md`) with full single-sample/`ciri-merge`/`ciri-assemble` atomic
  staging and the decision not to implement cohort spill reuse.
- Recorded the 2026-12-14 per-second CPU/RSS profiling and the full-chain
  benchmark re-test (`docs/03` "每秒 CPU/RSS profiling", `docs/01` dev-status
  entry, `docs/09` mouse-brain CIRI-long re-test); no code changed. The 24G
  fixture's 21.2 GiB Scan1 peak is re-attributed to resident BAM mmap pages:
  Scan1 workers decode from the shared mmap with a hard-coded 64 MiB
  `MADV_DONTNEED` threshold that the nominal ~64 MiB shards (63.909 MiB) never
  reach, and Scan1 has no end-of-shard eviction, so the whole 18.16 GiB BAM stays
  mapped until the stage ends. The 73 GiB RNA015434 BAM stays at ~5 GiB only
  because its shards (63.996 MiB) cross the threshold by 4 KiB at each shard
  tail (a knife-edge coincidence, not a data difference). Main single-sample
  stages run at 1536-1590% CPU on 16 cores; the remaining low-CPU time is
  straggler tails and serial post-processing. On the 883-sample cohort, phase 2
  slices samples into 16 contiguous buckets whose `.segments` volume spans
  58.5 MiB to 2,704.9 MiB (4.12x the mean), leaving ~20 s of single-core tail.
  The re-test shows no unexpected drift: 24G and RNA015434
  `.out/.bsj/.segments` are byte-identical to their baselines, 24G mature
  FASTA is byte-identical to truth, circAtlas zarr vs TSV shared files are
  byte-identical, and the mouse-brain cohort assembles byte-identically from
  two 2nd-pass generations; GTF/usage differences vs v0.3.2 are limited to the
  intended contract changes (removed `bsj_reads=0` rows, graph-structure
  `weight`/`weakness`, EM zero-compatibility and argmax-tie fixes).

### Cleanup
- Removed the retired CIRI-AS second sweep (whole-alignment read-group scan
  and BAM backward rescan) and the `as_cigar.rs` remnants; comments that
  named the stage "CIRI-AS" now say "segments".
- Removed the unused experimental `ForwardJunctionTable` /
  `collect_forward_junctions` / `MajorEdgeSupport.fsj` hook (negative result
  recorded in `docs/07` §11.1; CLI always passed `None`), eliminating the
  always-zero `fsj` field from cohort evidence spills and decoupling
  `src/ciri_as.rs` from raw BAM/SAM readers.
- Removed dead code: `Annotation::find_exon_match`,
  `choose_annotation_splice_boundary`, the write-only
  `MajorIsoformRecord.isoform_class`, and the unused
  `EmCandidate.isoform_id` field. `src/lib.rs`'s `pub mod tests` is now
  compiled only under `cfg(test)`.
- Resolved the rustfmt drift in `src/ciri_as.rs`, `src/em.rs` and
  `src/scan1.rs` (`cargo fmt --check` failed on these three files) and the
  remaining `cargo clippy --all-targets -- -D warnings` findings, all without
  behaviour change: `(len + 1) / 2` becomes `len.div_ceil(2)`, needless
  `as_deref_mut` / double borrows are removed, the `em.rs` compatibility
  test uses `slice::from_ref`, and the always-overwritten `expected_reads`
  initialiser is replaced by a declaration plus assignment.

### Verified
- Java CIRI3 parity on the chr1 fixture (`-t 16 --min-span 140 -s 0`):
  100% at the circRNA / read ID / read-assignment / FSJ levels;
  `.out`, `.bsj`, `.segments`, `.bedpe`, the FASTA files and
  `.isoforms.usage.tsv` are byte-identical to the pre-release build, and the
  GTF differs only by the negative-zero fix.
- circAtlas 883-sample hg38 cohort (`-t 16 --zarr`): 40.9 s wall, 6.67 GB
  peak RSS; `-t 1` and `-t 16` outputs are byte-identical. Against the 0.3.2
  binary every difference is an intended contract change above (22,503
  `score=0` `.bedpe` lines and 23,130 `bsj_reads=0` GTF rows no longer
  emitted; `weakness`/`weight` carry the graph-structure values; every other
  attribute of shared transcripts is identical). The negative-zero fix
  touches 401,517 GTF rows and 311,271 `isoforms.tsv` cells and nothing else.
- 5086-sample hg38 cohort (`-t 28`, 28-thread node): 887.0 s total versus
  2080.2 s before the phase-1/2/3 work (3,109,340 loci, 16,491 bins,
  identical record counts).
- Simulator two-sample pipeline (`tests/01_pipeline.sh`: BWA-MEM, minibwa,
  single-end and the two-pass cohort): exit 0; `--continue` reproduces the
  five single-sample outputs byte for byte (md5 check); both CIRI-long
  catalog-driven simulator profiles (default multi-isoform, 1 Gbp budget)
  complete; segments evaluation BSJ precision 0.999 / recall 0.79, outward
  precision 0.961 / recall 0.954; EM evaluation L1 0.054 / 0.053 (major
  recovery 2,079/2,401 and 2,102/2,413).
- `cargo test --release`: 259 passed, 0 failed, 1 ignored;
  `cargo fmt --check`, `cargo clippy --all-targets -- -D warnings` and
  `cargo check --all-targets --locked --offline` on Rust 1.85.0 pass.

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
  is resolved; all outputs stay byte-identical. Validated end to end on a
  5086-sample cohort: 54 min wall, 49.4GB peak RSS, exit 0.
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
  time 93.0s -> 83.6s. 5086-sample EM tail stragglers quantified: heaviest
  bin (8610 loci) 545.5s with all cores engaged - accepted for cohort
  scale; larger cohorts remain future work.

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
