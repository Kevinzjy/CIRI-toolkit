# CIRI-toolkit

`CIRI-toolkit` is a high-performance circRNA detection and isoform reconstruction toolkit for large-scale transcriptome data. It provides CIRI3-compatible BSJ detection, read-level circRNA segment reconstruction, high-confidence isoform sequence output, and IGV-ready review tracks.

## Performance

On one ~80 GB BAM (about 300 GB as SAM):

| Tool | Result | Runtime |
|---|---|---:|
| CIRI3 | BSJ detection | ~80 min |
| CIRI-toolkit | BSJ detection and isoform reconstruction | ~11.5 min |

## Prerequisites

- Rust >= 1.85.0 if building from source
- GCC >= 5
- `pigz` or `gzip`
- `samtools` on `PATH`, or set `SAMTOOLS=/path/to/samtools`

## Installation

From crates.io:

```bash
# Install Rust first if needed.
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh

cargo install ciri-toolkit
```

Linux x86-64 static binaries are on the
[GitHub releases page](https://github.com/Kevinzjy/CIRI-toolkit/releases).
To build from source:

```bash
git clone https://github.com/Kevinzjy/CIRI-toolkit.git
cd CIRI-toolkit
cargo build --release

./target/release/ciri --help
```

## Quick start

Single-sample run:

```bash
# Step 1. Align reads with BWA-MEM and write a BAM file.
# The BAM must stay in read-name order. **Do not coordinate-sort it.**
bwa mem -t <threads> -T 19 <bwa_index> <R1.fastq.gz> <R2.fastq.gz> \
  | samtools view -bS -@ <threads> -o <bam_file> -

# Or use minibwa (about 3-4x faster than BWA).
minibwa map -t <threads> -x sr --adap=no -m19 -s19 <bwa_index> <R1.fastq.gz> <R2.fastq.gz> \
  | samtools view -bS -@ <threads> -o <bam_file> -

# Step 2. Run CIRI-toolkit.
ciri \
  -i <bam_file> \
  -o <prefix> \
  -r <reference_fasta> \
  -a <annotation_gtf> \
  -t <threads>
```

Use BWA-MEM when you need the cleanest per-read BSJ assignments. minibwa is
faster; its circRNA loci and junction ratios match BWA, but roughly twice as
many false-positive BSJ reads.

### Differences from CIRI3

Detection uses the same BSJ, Scan2 rescue, and Summary stringency strategy as
CIRI3. The default filters are looser (`-s 0 --min-span 50`), so short and
low-stringency candidates stay available for segment and isoform
reconstruction. Only these filters differ:

| Parameter | CIRI-toolkit default | CIRI3 default |
|---|---:|---:|
| Stringency | `-s 0` | `-S 2` |
| Minimum circRNA span | `--min-span 50` | `-Min 140` |

By default, CIRI-toolkit reports extra short-span candidates relative to
CIRI3. For a head-to-head comparison with the same filters, the circRNA,
BSJ, and FSJ calls matched the CIRI3 `-S 0 -Min 50` run completely.

### `ciri` usage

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

### `ciri` Outputs

Main outputs: `*.out` (detected BSJs), `*.isoforms.gtf` (all assembled isoforms), and `*.isoforms.mature.fa` (full-length isoform sequences).

| Output | Note |
|---|---|
| `<prefix>.out` | circRNA result table in the CIRI3-compatible format
| `<prefix>.bsj` | mate-level BSJ read evidence for debugging
| `<prefix>.segments` | read-level BSJ, backward, and outward alignments
| `<prefix>.isoforms.gtf` | assembled circRNA structure in GTF format. Each `circRNA` feature represents one circRNA locus, and `transcript` and `exon` features represent circRNA isoforms and exons.
| `<prefix>.isoforms.all.fa` | sequences of all assembled circRNA isoforms
| `<prefix>.isoforms.mature.fa` | sequences of high-confidence circRNA isoforms (see [Isoform assembly levels](#isoform-assembly-levels))
| `<prefix>.isoforms.usage.tsv` | per-isoform usage matrix
| `<prefix>.bedpe` | IGV track of circRNA loci
| `<prefix>.segments.bam` | IGV track for visualizing BSJ read alignments
| `<prefix>.log` | run log |

#### `.out` Format

`<prefix>.out` uses the CIRI2/CIRI3-compatible 13-column format:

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

#### `.fa` circRNA isoform outputs

`<prefix>.isoforms.mature.fa` contains full-length assembled circRNA isoform
sequences for downstream sequence-based functional analysis. `<prefix>.isoforms.all.fa`
includes both full-length and low-confidence isoforms. FASTA IDs are
`<circRNA_id>.isoN`. Headers include `circRNA_id`, `strand`, `type`,
`evidence`, `len`, and `cirexon`, so you can filter further for your own
analysis.

##### Isoform assembly levels

BSJ reads, backward reads (BSJ-like reads whose precise junction site cannot
be determined), and outward reads (non-linear circRNA reads that do not span
the BSJ) are integrated to construct gene-level splice graphs. Only BSJ and
backward reads are then used to phase flanking junctions, while outward reads
add weak junction evidence only when at least two outward supporting reads are
detected. Exon chains are assembled into circRNA isoforms by a heuristic method
and quantified with an EM strategy. An `evidence` label is assigned to each
isoform based on how it was assembled:

| Type | Level | Usage |
| - | - | - |
| Mature | **`1_all_phased_junc`** | Every adjacent junction and the BSJ boundaries are phased by supporting read pairs. The assembled isoform has no internal gap >70 bp.
| Mature | **`2_unphased_junc`** | Every junction is supported by circular read pairs, but some adjacent junctions are not phased on the same read. The assembled isoform has no internal gap >70 bp.
| Mature | **`3_ref_guided_exon`** | Some junction boundaries are taken from the GTF annotation (`low_confidence_junctions > 0`). All exons are still covered by circular reads. The assembled isoform has no internal gap >70 bp.
| Mature | **`4_single_gapped_exon`** | Single-exon circRNA in which most bases are supported by circular reads, but the exon has an internal gap >70 bp. The full-length sequence can still be strongly supported.

Specifically, some exons could be chosen only from annotated exon chains
(`8_zero_cov_exon`), but no circular reads support their inclusion or skipping.
Other exons have internal gaps >70 bp with no spanning reads, which may contain
undetected internal junctions. These low-confidence isoforms are categorized by
full-length base coverage:

| Type | Level | Usage |
| - | - | - |
| Estimate | **`5_high_cov_iso`** | At least 50% of the bases are covered.
| Estimate | **`6_mid_cov_iso`** | 10–50% of the bases are covered.
| Estimate | **`7_low_cov_iso`** | Less than 10% of the bases are covered.
| Estimate | **`8_zero_cov_exon`** | A low-confidence isoform is placed at this level once at least one exon has no supporting circular read. 

#### `.gtf` Outputs

`<prefix>.isoforms.gtf` records circRNA loci, circRNA isoforms and 
circular exons in a standard GTF file.

`circRNA` features:

- `gene_id`: locus ID, `chr:start|end`
- `source_gene_id`, `gene_name`, `gene_type`: all same-strand genes
  overlapping the locus, in genomic order and comma-separated when the BSJ
  spans multiple genes; `NA` if unannotated
- `circ_type`: genomic class of the locus
- `bsj_reads`: junction reads reported for this locus
- `isoform_count`: number of expressed isoforms
- `level`: locus confidence from its best isoform: `1` if the locus has a
  junction-proven isoform, `2` if its best isoform is mature with only
  exon-level evidence, `3` if only estimates are assembled

`transcript` features:

- `type`: `mature` (evidence level 1–4) or `estimate` (evidence level 5–8)
- `evidence`: [evidence-level tag](#isoform-assembly-levels)
- `score`: percentage of bases covered by read segments (0–100)
- `bsj_reads`: estimated BSJ reads for this isoform
- `weight`: sum of effective edge weights on the chosen splice-graph path, kept for debugging
- `weakness`: weakest edge weight on the chosen path, kept for debugging
- `exon_count`: number of exons
- `isoform_len`: length of the isoform
- `low_confidence_junctions`: internal junctions with no BSJ or backward
  read support

`exon` features: 

- `exon_reads`: weighted read support for this exon. A value near 0 means there is no overlapping segment.
- `exon_cov`: fraction of the exon whose bases are detected by any aligned
  segment (0–1), using the same covered-base interval-union semantics as `score`
- `exon_boundary`: sources of the left and right boundaries. `bsj` comes from the
  circRNA BSJ site, `junc` is a read-supported junction, `ref` is an annotated
  boundary, and `pad` means the exon has internal gaps but is extended to the
  flanking BSJ sites. An internal junction can still fall inside these exons.
- `exon_class` records the exon evidence level:

| Exon class | Exon boundaries | Base coverage |
| - | - | - |
| `full_assembled` | Direct evidence from circular reads | No internal gap >70 bp |
| `full_annotated` | Inferred from gene annotation | No internal gap >70 bp |
| `gapped_assembled` | Direct evidence from circular reads | Has an internal gap >70 bp |
| `gapped_annotated` | Inferred from gene annotation | Has an internal gap >70 bp |
| `ref_only` | Inferred from gene annotation | No supporting reads (inferred from annotated exon chains; only present in `estimate` isoforms) |

Users can further judge each exon's confidence from its coverage (`exon_cov`) and
length (`exon_len`), and filter for suspiciously long exons that lack enough evidence.

## Multi-sample analysis

CIRI-toolkit uses a two-pass scan to improve full-length assembly. BSJ sites from
all samples are first merged. Backward reads (BSJ-like reads without a precise BSJ
site) and outward reads (circular reads that do not span the BSJ) are then recovered
at each BSJ locus, even when that sample has no BSJ reads. Finally, `ciri-assemble`
uses BSJ, backward, and outward read pairs from all samples to assemble full-length
isoforms, which substantially improves assembly performance over the original
`CIRI-full` strategy.

```bash
# Pass 1. Detect BSJ sites. This writes only <prefix>.out.
ciri -i sample1.bam -o sample1_1st_pass -r ref.fa -a annotation.gtf -s 0 --1st-pass
ciri -i sample2.bam -o sample2_1st_pass -r ref.fa -a annotation.gtf -s 0 --1st-pass

# Union the BSJ sites into one catalog.
ciri-merge -i sample1_1st_pass.out sample2_1st_pass.out -o 1st_pass.bed

# Pass 2. Recount every sample against that catalog.
ciri -i sample1.bam -o sample1_2nd_pass -r ref.fa -a annotation.gtf --circ 1st_pass.bed -s 0 --2nd-pass
ciri -i sample2.bam -o sample2_2nd_pass -r ref.fa -a annotation.gtf --circ 1st_pass.bed -s 0 --2nd-pass

# Sample list: sample name, then the pass-2 prefix.
printf "sample1\tsample1_2nd_pass\n" > sample_list.tsv
printf "sample2\tsample2_2nd_pass\n" >> sample_list.tsv

# Assemble isoforms across the cohort.
ciri-assemble -i sample_list.tsv -o merged -r ref.fa -a annotation.gtf -t 16

# If you have large cohort (n > 1_000), use --zarr to store sparse matrices
ciri-assemble -i sample_list.tsv -o merged -r ref.fa -a annotation.gtf -t 16 --zarr
```

`ciri-assemble` writes `merged.bedpe`, `merged.isoforms.gtf`,
`merged.isoforms.all.fa`, `merged.isoforms.mature.fa`, and `merged.log`, in
the same form as the single-sample analysis. The additional files `merged.bsj.tsv`,
`merged.ratio.tsv`, and `merged.isoforms.usage.tsv` report per-sample BSJ read
counts, junction ratios, and isoform usage. `merged.switching.tsv` also records
isoform switching events and the covariance of each isoform's usage.

For large cohorts, `ciri-assemble --zarr` replaces those three matrix TSVs with one
sparse Zarr store (see [Reading the `--zarr` matrix store](#reading-the---zarr-matrix-store)).

### `ciri-assemble` options

```bash
Integrative assemble of circRNA isoforms from multi-sample segments

Usage: ciri-assemble [OPTIONS] --in <SAMPLE_LIST> --out <OUT_PREFIX> --ref <REF_FASTA> --anno <GTF>

Options:
  -i, --in <SAMPLE_LIST>   Sample list TSV
  -o, --out <OUT_PREFIX>   Output prefix
  -r, --ref <REF_FASTA>    Reference genome FASTA
  -a, --anno <GTF>         GTF annotation file
  -t, --threads <THREADS>  Number of parallel worker threads (0 = auto) [default: 0]
      --zarr               Write bsj/ratio/usage matrices as a chunked CSR Zarr instead of TSV files
  -h, --help               Print help
  -V, --version            Print version
```

### Reading the `--zarr` matrix store

For large cohorts the three dense matrix TSVs (`<prefix>.bsj.tsv`,
`<prefix>.ratio.tsv`, `<prefix>.isoforms.usage.tsv`) get slow to write and are
almost entirely filled with zeros. `ciri-assemble --zarr` replaces them with one
chunked sparse store, which scales to thousands of samples:

```bash
ciri-assemble -i sample_list.tsv -o merged -r ref.fa -a annotation.gtf -t 16 --zarr
```

This writes `<merged>.matrix.zarr` (Zarr v2 layout, scipy-style CSR arrays,
zstd-compressed) plus three plain-text tables:

```
merged.matrix.zarr/
├── circRNA.tsv        # circRNA feature table (coordinates, gene(s), circ_type, level, ...)
├── isoforms.tsv       # isoform feature table (type, evidence, exon_lens/intron_lens, ...)
├── samples.tsv        # sample_id column, one row per sample
├── bsj/               # circRNA x sample BSJ read counts (int32)
├── ratio/             # circRNA x sample junction ratios (float32)
└── isoform_usage/     # isoform x sample EM usage (float32)
```

`circRNA.tsv` indexes the rows of `bsj/` and `ratio/`, `isoforms.tsv` indexes
the rows of `isoform_usage/`, and `samples.tsv` indexes the columns of all
three matrices. Each matrix group stores three 1-D Zarr arrays (`data`,
`indices`, `indptr`) forming a scipy CSR matrix. Absent-cell semantics:

- `bsj` and `ratio`: an absent cell means 0 (that sample has no BSJ reads at
  this locus). Fill absent cells with 0 when densifying.
- `isoform_usage`: an absent cell means NA (the sample had no BSJ reads at this
  locus, i.e. usage was not measured). A *stored* 0.0 means measured but EM
  assigned no reads to that isoform. Stored zeros are meaningful, so do **not**
  call `eliminate_zeros()` on this matrix.

Read it from Python (`pip install zarr numpy scipy pandas`) with the
companion loader `scripts/ciri_matrix_zarr_load.py`, which validates the
store's `.zattrs` `schema` / `schema_version` header and applies the
absent-cell semantics for you (`bsj`/`ratio` fill 0, `usage` fills NaN for
unmeasured samples and keeps stored zeros distinct):

```python
import sys
sys.path.insert(0, "scripts")
from ciri_matrix_zarr_load import CircMatrixStore

store = CircMatrixStore("merged.matrix.zarr")
print(store.summary())
bsj = store.bsj(dense=True)     # DataFrame; absent cells = 0
ratio = store.ratio(dense=True)
usage = store.usage(dense=True) # NaN = not measured; stored 0.0 = unassigned
per_sample = store.detection_counts()
```

The underlying arrays are plain scipy CSR (`store.group["bsj/data"]`,
`.../indices`, `.../indptr`) if you prefer to read them without the loader.

## Test the installation

The [v0.3.1 release](https://github.com/Kevinzjy/CIRI-toolkit/releases/download/v0.3.1/test_data.tar.gz)
includes `test_data.tar.gz`, a pipeline for a 500 Mb region of chr1. `00_prep.sh`
builds the BWA-MEM and minibwa indexes. `01_pipeline.sh` then runs
`ciri-simulator`, `ciri` (full run, `--continue`, 1st-pass, 2nd-pass, and
single-end), `ciri-merge`, `ciri-assemble`, and a minibwa mapping test.

```bash
# 1. Extract the test data into the source checkout's tests/ directory.
#    The pipeline runs `cargo run --release`, so tests/ must stay inside
#    the checkout, with Cargo.toml in its parent directory.
cd /path/to/CIRI-toolkit/tests
tar zxvf /path/to/test_data.tar.gz

# 2. Build the chr1 indexes (BWA-MEM and minibwa).
sh 00_prep.sh

# 3. Run the full test pipeline.
sh 01_pipeline.sh
```

You need `bwa`, `minibwa`, and `samtools` on `PATH`, plus a local Rust
toolchain.

Results go to `tests/run/`: `run/two_sample/` is the isoform-switching
example, and `run/ciri_long/` is the CIRI-long catalog example. To start
over, run `rm -rf tests/run`.

## Simulate reads

`ciri-simulator` writes paired-end reads and simulated truth from a 
reference genome and annotation.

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

Each run writes:

- `<prefix>_1.fq.gz`, `<prefix>_2.fq.gz`: paired-end reads
- `<prefix>.annotation.gtf`: linear annotation with circRNA exons masked, for de novo evaluation
- `<prefix>.isoforms.tsv`: simulated isoform truth 
- `<prefix>.reads.tsv`: simulated read-pair truth

To simulate two samples that share the same BSJ sites but undergo major
isoform switching, pass two prefixes and set `--switching-event`:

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

Each prefix gets its own FASTQ, simulation answers, and `<prefix>.usage.tsv`
that contains the sample's relative isoform usage.

### CIRI-long mode

`ciri-simulator` can also simulate circRNA isoforms from a reference circRNA
GTF. Convert that GTF from CIRI-long collapse output with
`scripts/collapse_info_to_circ_gtf.py`. The `bsj_reads` attribute sets
per-locus expression instead of a uniform `--circ-coverage`.

Convert CIRI-long `collapse.info` into the circRNA catalog GTF:

```bash
python3 scripts/collapse_info_to_circ_gtf.py \
  --collapse-info <collapse_info_path> \
  --out <circ_catalog_gtf> \
  --min-bsj-reads 3 \
  --require-canonical-known
```

| Option | Meaning |
|---|---|
| `--collapse-info` | CIRI-long `collapse.info` file (tab-separated, column 6 = BSJ read count) |
| `--out` | Output circRNA catalog GTF for `ciri-simulator --ciri-long` |
| `--min-bsj-reads` | Minimum junction-read count to keep a locus (default: keep all) |
| `--chrom` | Optional chromosome filter (e.g. `chr1` for quick testing) |
| `--require-canonical-known` | Restrict to canonical AG-GT/AG-GC/AC-AT/AT-AC motifs |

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

| Option | Meaning |
|---|---|
| `--ciri-long <GTF>` | CIRI-long circRNA GTF with exon structure and `bsj_reads` |
| `--bsj-fraction <FLOAT>` | Target share of read pairs that cross a BSJ (0.01 = 1%). Per-locus coverage is scaled to hit this share |
| `--total-size <SIZE>` | Total bases per sample (`24G` = 24 Gbp). Linear background is filled in to reach it |
| `--multi-isoform-ratio <FLOAT>` | Fraction of loci that gain synthetic alternative isoforms (0.0–1.0) |
| `--max-isoforms <N>` | Maximum isoforms per locus, including the major isoform (default 4) |
| `--allow-novel-loci` | Keep circRNA loci that match no annotated gene |
| `--no-shuffle` | Write reads in generation order. By default they are shuffled |

Output files are the same as a standard simulation run.
