# CIRI-toolkit

`CIRI-toolkit` is a high-performance circRNA detection and isoform reconstruction toolkit for large-scale transcriptome data. It provides CIRI3-compatible BSJ detection, read-level circRNA segment reconstruction, high-confidence isoform sequence output, and IGV-ready review tracks.

## Performance Benchmarking

Benchmark dataset: ~80 GB BAM file (~300 GB SAM).

| Tool / workflow | Output scope | Runtime |
|---|---|---:|
| CIRI3 | BSJ detection | ~80 min |
| CIRI-toolkit | BSJ detection + isoform reconstruction | ~11.5 min |

## Prerequisites

- Rust >= 1.85.0 if building from source
- GCC >= 5
- `pigz` or `gzip`
- `samtools` in `PATH`, or set `SAMTOOLS=/path/to/samtools`

## Installation

The recommended installation method is Cargo:

```bash
# Install Rust first if needed.
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh

# Install CIRI-toolkit from crates.io.
cargo install ciri-toolkit
```

Alternatively, you can download the prebuilt Linux x86-64 static binaries from
the [GitHub release page](https://github.com/Kevinzjy/CIRI-toolkit/releases)
and verify them with the attached `.sha256` checksum. The binaries are
musl-linked against the generic x86-64 CPU baseline and do not require the
host glibc, so they run on older distributions such as CentOS 7 without
Docker. Or build CIRI-toolkit from source:

```bash
git clone https://gitee.com/rna-lab/CIRI-toolkit.git
cd CIRI-toolkit
cargo build --release

# Run the compiled binary
./target/release/ciri --help
```

### Linux x86-64 static binaries

Prebuilt Linux x86-64 static binaries are attached to each [GitHub
release](https://github.com/Kevinzjy/CIRI-toolkit/releases). Download and
verify a release tarball:

```bash
sha256sum -c ciri-toolkit-*-linux-x86_64-musl.tar.gz.sha256
tar -xzf ciri-toolkit-*-linux-x86_64-musl.tar.gz
./ciri --help
```

The binaries target the generic x86-64 CPU baseline and do not require the host
glibc, so they are suitable for older distributions such as CentOS 7. Docker is
not needed to run them. `samtools` remains a runtime dependency for BAM input,
and `ciri-simulator` uses `pigz` when available and otherwise falls back to
`gzip`.

To reproduce the release package on an x86-64 host with Docker:

```bash
cd docker
make package
```

`make package` writes the tarball under `docker/dist/`; the release workflow
also attaches a SHA-256 checksum. See `docker/README.md` for verification
details.

## Quick Start

```bash
# Step 1. Align reads with BWA-MEM and write a BAM file.
# NOTE: BAM must **NOT** be coordinate-sorted.
bwa mem -t <threads> -T 19 <bwa_index> <R1.fastq.gz> <R2.fastq.gz> \
  | samtools view -bS -@ <threads> -o <bam_file> -

# Step 2. Run CIRI-toolkit.
ciri \
  -i <bam_file> \
  -o <prefix> \
  -r <reference_fasta> \
  -a <annotation_gtf> \
  -t <threads>
```

**Mapper note:** BWA-MEM is the recommended default for production runs.
Do not use minibwa by default: current real-data use shows only limited
runtime savings and lower sensitivity than BWA. Keep it for explicit mapper
evaluation only.

**CIRI3 comparison note:** the command above uses the CIRI-toolkit downstream
defaults (`-s 0 --min-span 50`), not CIRI3's stricter default result policy.
See [Default differences from CIRI3](#default-differences-from-ciri3).

## Usage

```text
CIRI-toolkit: fast circRNA detection and isoform reconstruction

Usage: ciri [OPTIONS] --in <IN_SAM> --out <OUT_PREFIX> --ref <REF_FASTA>

Required arguments:
  -i, --in <SAM/BAM>              Input SAM/BAM file
  -o, --out <PREFIX>              Output prefix
  -r, --ref <FASTA>               Reference genome FASTA

Optional arguments:
  -a, --anno <GTF>                GTF annotation file
  -m, --mapq <MIN_MAPQ>           Minimum MAPQ for candidate BSJ reads (default: 10)
  -s, --stringency <LEVEL>        Stringency level [0/1/2] (default: 0)
  --min-span <SIZE>               Minimum circRNA span (default: 50)
  --max-span <SIZE>               Maximum circRNA span (default: 200000)
  --linear-range-size-min <SIZE>  Linear competitor search range size (default: 50000)
  -t, --threads <THREADS>         Number of worker threads (default: auto)
  -M, --mem-per-thread <MEM>      Maximum memory per thread (default: 512M; e.g., 2G)

Advanced arguments:
  --circ <BED6>                   External BED6 circRNA catalog from `ciri-merge`
  --1st-pass                      Output only `<prefix>.out` for first-pass BSJ detection
  --2nd-pass                      Output only `<prefix>.segments` for second-pass segment detection

Debugging arguments:
  --trace <READS>                 Comma-separated read IDs to trace in Scan1/Scan2
  --debug                         Keep internal pipeline temporary files
  --perf                          Write profiling report to `<prefix>.perf.log`
  --continue                      Rebuild isoforms only from existing `<prefix>.out` + `<prefix>.segments`
  -h, --help                      Print help
  -v, --version                   Print version
```

### Default differences from CIRI3

CIRI-toolkit keeps the CIRI3 BSJ detection, Scan2 rescue, and Summary
stringency formulas, but its command-line defaults are intentionally relaxed to
retain candidates for downstream segment and isoform reconstruction. This is an
interface-level policy difference; it applies to the complete BWA workflow.

| Policy | CIRI-toolkit default | CIRI3 default |
|---|---:|---:|
| Stringency | `-s 0` | `-S 2` |
| Minimum circRNA span | `--min-span 50` | `-Min 140` |

Therefore, do not compare default CIRI-toolkit output directly with default
CIRI3 output. Use the following mapping:

- CIRI3 default result policy: add `-s 2 --min-span 140`.
- Explicit CIRI3 `-S 0` comparison: still add `--min-span 140` (for example,
  `-s 0 --min-span 140`).
- Downstream segment/isoform discovery: keep `-s 0` and choose `--min-span`
  according to the desired candidate-retention policy.

As a concrete real-data example, RNA015434_S1 showed many Rust-only short-span
candidates when comparing CIRI-toolkit `--min-span 50` with CIRI3 `-Min 140`.
With `-s 0 --min-span 140`, circRNA, BSJ, and FSJ results reached 100% parity
against the explicit CIRI3 `-S 0` run.

## Outputs

The main output files are:

- `<prefix>.out`: CIRI3-compatible circRNA result table
- `<prefix>.bsj`: mate-level BSJ evidence display used for review/debugging
- `<prefix>.segments`: read-level BSJ/backward/outward segments
- `<prefix>.isoforms.gtf`: circRNA isoform audit table for all expressed candidates; one gene-level `circRNA` row per locus plus `transcript`/`exon` rows per candidate isoform (ranked by EM usage, `.iso1` = EM major). `transcript` rows carry isoform-level attributes (`gene_id`, `transcript_id`, `source_gene_id`, `type`, `evidence`, `weakness`, `score`, `bsj_reads`, `weight`, `exon_count`, `isoform_len`, `low_confidence_junctions`); `exon` rows carry per-exon evidence (`gene_id`, `transcript_id`, `exon_class`, `exon_reads`, `exon_cov`, `exon_boundary`, `exon_number`)
- `<prefix>.isoforms.all.fa`: all expressed candidate isoform sequences; FASTA IDs use `<circRNA_id>.isoN` and headers keep compact sequence/filter fields such as `type`, `evidence`, `len`, and `cirexon`
- `<prefix>.isoforms.mature.fa`: sequence-ready subset (reliability-ladder tiers 1-4 with nonzero EM usage) of the above, intended for downstream functional annotation; renamed from `passed.fa` on 2026-11-27
- `<prefix>.isoforms.usage.tsv`: per-isoform EM usage (`circRNA_id`, `isoform_id`, `usage`)
- `<prefix>.bedpe`: IGV-compatible BSJ anchor track; regenerated at the isoform stage as the pseudo-all review track (locus BSJ arcs plus one internal-junction arc per candidate isoform, filterable by isoform name)
- `<prefix>.segments.bam` and `<prefix>.segments.bam.bai`: IGV-compatible segment alignments
- `<prefix>.log`: run log

### `.out` Format

`<prefix>.out` uses the CIRI3-compatible 13-column format:

```text
1.  circRNA_ID
2.  chr
3.  circRNA_start
4.  circRNA_end
5.  #junction_reads
6.  SM_MS_SMS
7.  #non_junction_reads
8.  junction_reads_ratio
9.  circRNA_type
10. gene_id
11. strand
12. junction_reads_ID
13. Score
```

### Full-length isoform sequence assembly

`<prefix>.isoforms.all.fa` contains every expressed candidate isoform, and
`<prefix>.isoforms.mature.fa` keeps the sequence-ready subset: reliability
ladder tiers 1-4 (`type=mature`) with nonzero EM usage. Each isoform carries
an 8-tier reliability ladder in its `evidence` attribute
(`1_all_phased_junc` / `2_unphased_junc` / `3_ref_guided_exon` /
`4_single_gapped_exon` are `mature`; `5_high_cov_iso` / `6_mid_cov_iso` /
`7_low_cov_iso` / `8_zero_cov_exon` stay `estimate`). The FASTA header
includes `type` and `evidence` fields so users can choose a filtering strategy
that matches the tolerance of their downstream analysis.

Recommended filtering criteria:

- For the highest-confidence sequence set, use `<prefix>.isoforms.mature.fa`;
  it keeps only `type=mature` records. The mature gate requires no
  `ambiguous_exon` (unresolved long block), no `unconfident_long_exon`
  (giant low-coverage unannotated long exon), and every exon read-covered
  (no `ref_only` exon class). Coverage never promotes an estimate into
  `mature`.
- For a recall-oriented set, start from `<prefix>.isoforms.all.fa` and include
  `type=estimate` records; coverage grades (`5_high_cov_iso` >= 50%) indicate
  broadly covered chains whose structure still failed the mature gate.
- Records containing `ambiguous_exon` or `unconfident_long_exon` evidence
  suffixes stay in `all.fa` to preserve recall, but should be treated as
  lower-confidence candidates in sequence-sensitive downstream analyses.

### How exons and isoform classes are determined

Isoform chains are assembled from read-supported splice junctions
(BSJ-phased and circular backward junctions; an outward internal junction also
contributes weak structural evidence only when supported by at least two
outward reads), graded by an 8-tier reliability ladder (2026-11-27):

1. **`1_all_phased_junc`** (`mature`) — every junction (including the implicit
   BSJ boundaries) is covered by read-chain phasing.
2. **`2_unphased_junc`** (`mature`) — every internal junction has circular
   read support (`low_confidence_junctions=0`) but adjacent-junction
   co-occurrence (phasing) is missing.
3. **`3_ref_guided_exon`** (`mature`) — some connections are
   annotation-inferred (`low_confidence_junctions>0`); exons stay
   read-covered.
4. **`4_single_gapped_exon`** (`mature`) — a single exon with read coverage
   but no gap-free tiling proof; the interior may still hide junctions.
5-8. **`5_high_cov_iso` / `6_mid_cov_iso` / `7_low_cov_iso` /
   `8_zero_cov_exon`** (`estimate`) — the structural gate failed (an
   unresolved long block, a giant low-coverage unannotated long exon, or a
   zero-coverage exon); tiers 5-7 grade the isoform aggregate coverage
   (>=50% / 10-50% / <10%) and tier 8 fires when any exon has no read
   coverage at all. Coverage never promotes an estimate into `mature`.

Per-exon evidence lives on the `exon` rows: `exon_class`
(`ref_only` / `unresolved_long_exon` / `weak_long_exon` / `gapped_exon` /
`5p|3p|both_ref_corrected` / `assembled`, worst-first), `exon_reads`
(read-evidence weight), `exon_cov` (covered fraction 0-1), and
`exon_boundary` (left+right over `bsj` / `junc` / `ref` / `open`).

**`weak_long_exon`** marks exons longer than 2 kb that no single GENCODE exon
fully contains, in isoforms whose aggregate `score` is below 10% — i.e. a
novel long exon that neither annotation knows nor reads cover. The
score < 10% condition is evaluated at the ISOFORM level (the same threshold
as the `unconfident_long_exon` gate), not per exon; the exon rows themselves
carry `exon_cov` so per-exon coverage is still visible.

Mature tiers deliberately ignore coverage: junction-level proof (tiers 1-2)
and a complete read-covered chain (tiers 3-4) are the maturity contract. On
the circAtlas hg38 benchmark the mature-locus ratio (83.1%) matches
CIRI-full's own mature proportion (83.7%).

### `<prefix>.isoforms.gtf` audit attributes

The GTF uses a gene/transcript hierarchy: one `circRNA` row per locus
(gene-level) and one `transcript` row plus `exon` rows per candidate isoform.

`circRNA` row attributes:

- `gene_id` — circRNA locus ID (`chr:start|end`); `source_gene_id`,
  `gene_name`, `gene_type` — host-gene annotation (NA when unannotated);
- `circ_type` — locus genomic classification; `bsj_reads` — Summary junction
  reads at this locus; `isoform_count` — number of expressed isoforms;
- `level` — per-locus confidence tier: `1` every isoform is `mature`, `2` at
  least one isoform is a trusted estimate (would pass the FASTA gate), `3`
  otherwise.

`transcript` row attributes (isoform level):

- `type` — `mature` (ladder tiers 1-4) or `estimate` (tiers 5-8);
- `evidence` — first token is the tier label (number + explanation, see the
  ladder above); comma-separated suffixes are exon-level structural flags
  (`ambiguous_exon` = an unresolvable long block,
  `unconfident_long_exon` = a >2kb unannotated long exon under 10% coverage);
- `score` — percent of the isoform length covered by read segments (0-100);
- `bsj_reads` / `weight` — EM expected BSJ reads of this isoform;
  `weakness` — weakest edge support on the selected path (audit-only);
- `exon_count`, `isoform_len` — structural summary;
- `low_confidence_junctions` — number of internal junctions without any
  BSJ/backward read support (±3bp tolerance); 0 for tiers 1/2/4, >0 for
  tier 3 and estimates. Audit-only: attributes do not influence assembly.

`exon` row attributes (per-exon level, 2026-11-27):

- `exon_class` — worst-first evidence label: `ref_only` (no read evidence;
  annotation projection alone), `unresolved_long_exon` (retained block whose
  interior could not be explained by reads or annotation), `weak_long_exon`
  (>2kb, no full GENCODE containment, isoform `score` < 10%), `gapped_exon`
  (covered fraction < 1.0 — any uncovered base), `5p_ref_corrected` / `3p_ref_corrected` /
  `both_ref_corrected` (fully covered but at least one boundary is
  annotation-derived; strand decides which genomic side is 5'), or
  `assembled` (every base covered, read-proven boundaries);
- `exon_reads` — per-exon read-evidence weight (≈0 = no overlapping segment);
- `exon_cov` — covered fraction of the exon (0-1, same weighting as `score`);
- `exon_boundary` — left+right boundary provenance over `bsj` (circRNA
  anchor), `junc` (read-supported junction), `ref` (annotation boundary),
  `open` (coverage-defined truncation; true end unknown).

`mature.fa` admission: ladder tiers 1-4 (`type=mature`) pass when expressed;
tiers 5-8 never pass, regardless of coverage. All written isoforms already
carry nonzero EM usage.

## Multi-sample integration

For multi-sample integrated analysis, `ciri` provides a two-pass
workflow:

```bash
# Run the first pass: BSJ detection
ciri -i sample1.bam -o sample1_1st_pass -r ref.fa -a annotation.gtf -s 0 --1st-pass
ciri -i sample2.bam -o sample2_1st_pass -r ref.fa -a annotation.gtf -s 0 --1st-pass

# Merge detected BSJ sites
ciri-merge -i sample1_1st_pass.out sample2_1st_pass.out -o 1st_pass.bed

# Run the second pass: segment detection
ciri -i sample1.bam -o sample1_2nd_pass -r ref.fa -a annotation.gtf --circ 1st_pass.bed -s 0 --2nd-pass
ciri -i sample2.bam -o sample2_2nd_pass -r ref.fa -a annotation.gtf --circ 1st_pass.bed -s 0 --2nd-pass

# Prepare the sample list
printf "sample1\tsample1_2nd_pass\n" > sample_list.tsv
printf "sample2\tsample2_2nd_pass\n" >> sample_list.tsv

# Integrated assembly of circRNA isoforms
ciri-assemble -i sample_list.tsv -o merged -r ref.fa -a annotation.gtf
```

The final `merged.isoforms.all.fa` / `merged.isoforms.mature.fa` and
`merged.isoforms.gtf` contain co-assembled isoform structures and sequences
(`merged.isoforms.usage.tsv` carries per-sample EM usage, `merged.bedpe` the
pseudo-all review track). Isoform reconstruction and multi-sample assembly currently
run with the EM quantification loop parallelized across BSJ loci
(deterministic, order-preserving execution; sample ingest currently runs
serially). This stage is fast on current validation datasets.

## Generate simulation datasets with `ciri-simulator`

CIRI-toolkit also includes `ciri-simulator`, which generates paired-end circRNA reads and structured truth tables from a reference genome and annotation.

```bash
ciri-simulator \
  -r <reference_fasta> \
  -a <source_gtf> \
  -o <prefix> \
  --circ-count 100 \
  --circ-coverage 10 \
  --linear-coverage 0.1 \
  --exon-exclusive-rate 0.25 \
  --seed 5
```

Simulator outputs:

- `<prefix>_1.fq.gz` and `<prefix>_2.fq.gz`: simulated paired-end reads
- `<prefix>.annotation.gtf`: masked linear annotation for de novo evaluation
- `<prefix>.isoforms.tsv`: isoform-level truth table
- `<prefix>.reads.tsv`: read-pair-level truth table

To generate a matched two-sample fixture with shared circRNA/isoform structures
and controlled major isoform switching, pass two output prefixes and set
`--switching-event`:

```bash
ciri-simulator \
  -r <reference_fasta> \
  -a <source_gtf> \
  -o sample1 sample2 \
  --circ-count 1000 \
  --circ-coverage 100 \
  --linear-coverage 10 \
  --switching-event 200
```

The simulator writes the normal per-sample FASTQ/truth files for each prefix.
It also writes `<sample1>.usage.tsv` and `<sample2>.usage.tsv` with per-sample
isoform usage truth.

### CIRI-long mode: expression-weighted multi-isoform simulation

For realistic multi-isoform benchmarks driven by real CIRI-long data, pass
`--ciri-long <GTF>` with a CIRI-long-derived circRNA annotation GTF (generated
by `scripts/collapse_info_to_circ_gtf.py`). The GTF's `bsj_reads` attribute
provides per-locus expression weighting, replacing uniform `--circ-coverage`.

```bash
ciri-simulator \
  -r <reference_fasta> \
  -a <annotation_gtf> \
  --ciri-long <circ_catalog_gtf> \
  --bsj-fraction 0.01 \
  --total-size 24G \
  --multi-isoform-ratio 0.8 \
  --max-isoforms 4 \
  --allow-novel-loci \
  -o sim_24g
```

| Parameter | Description |
|---|---|
| `--ciri-long <GTF>` | CIRI-long-derived circ GTF with exon structure and `bsj_reads` attribute |
| `--bsj-fraction <FLOAT>` | Target BSJ read-pair fraction of total pairs (e.g., 0.01 = 1%); auto-computes per-locus coverage scaling |
| `--total-size <SIZE>` | Total sequencing output per sample (e.g., `24G` = 24 Gbp); auto-fills linear background |
| `--multi-isoform-ratio <FLOAT>` | Fraction of loci to expand with synthetic alternative isoforms (0.0–1.0) |
| `--max-isoforms <N>` | Maximum total isoforms per locus (including major; default 4) |
| `--allow-novel-loci` | Allow circ loci that match no annotation gene as novel circRNA loci |
| `--no-shuffle` | Disable output read shuffling (default: shuffled for realistic interleaving) |

Output: `<prefix>_1.fq.gz` / `<prefix>_2.fq.gz` + `.annotation.gtf` + `.isoforms.tsv` + `.reads.tsv`.
