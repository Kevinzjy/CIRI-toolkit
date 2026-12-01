---
name: ciri-toolkit-bwa-minibwa-workflow
description: Run CIRI-toolkit on BWA-MEM or minibwa paired-end alignments, including the chr1 simulator smoke test, single-sample runs, the multi-sample two-pass workflow, and an overview of generated outputs.
---

# CIRI-toolkit BWA/minibwa Workflow

Use this skill when the task involves running CIRI-toolkit on BWA-MEM or
minibwa paired-end mapper output, including input preparation, smoke testing,
single-sample and multi-sample runs, and inspecting outputs.

## Input Requirements

- Keep BAM/SAM input in read-pair traversal order: use the original `bwa mem`
  output order or `samtools sort -n`. Coordinate-sorted input is not a valid
  preprocessing step; CIRI-toolkit depends on consecutive QNAME assembly, and
  coordinate sorting breaks read groups so BSJ detection will return almost
  nothing.

## Mapper Commands

Use BWA-MEM as the default alignment path:

```bash
bwa mem -t <threads> -T 19 <ref.fa> <R1.fq.gz> <R2.fq.gz> \
  > <sample>.sam
samtools view -bS -@ <threads> -o <sample>.bam <sample>.sam
```

Use minibwa as the faster alternative:

```bash
minibwa map -t <threads> -x sr --adap=no -m19 -s19 <ref.fa> <R1.fq.gz> <R2.fq.gz> \
  > <sample>.sam
samtools view -bS -@ <threads> -o <sample>.bam <sample>.sam
```

Do not add `-Y` to the minibwa command. When running multiple samples, use
the same mapper for all samples.

## Quick Start (chr1 Smoke Test)

The chr1 fixture (`tests/chr1/chr1.fa`, `tests/chr1/chr1.gtf`,
`tests/chr1/ciri-long.gtf`) ships in the release attachment
`test_data.tar.gz`; `tests/00_prep.sh` rebuilds the BWA-MEM and minibwa
indexes on a fresh machine. The end-to-end smoke test is:

```bash
tests/00_prep.sh
tests/01_pipeline.sh   # simulator -> bwa/minibwa -> ciri -> merge -> assemble
```

Test outputs are written under `tests/run/`; remove them with
`rm -rf tests/run`.

## Single-Sample Run

```bash
ciri \
  -i <sample>.bam \
  -o <prefix> \
  -r <ref.fa> \
  -a <annotation.gtf> \
  -t <threads> \
  -s 0
```

A successful run generates:

- `<prefix>.out`
- `<prefix>.bsj`
- `<prefix>.bedpe` (BSJ-only arcs in the isoform stage)
- `<prefix>.segments`
- `<prefix>.segments.bam` and `<prefix>.segments.bam.bai`
- `<prefix>.isoforms.gtf`
- `<prefix>.isoforms.all.fa`
- `<prefix>.isoforms.mature.fa`
- `<prefix>.isoforms.usage.tsv`

## Multi-Sample Two-Pass Workflow

```bash
ciri -i <sample1>.bam -o <sample1>.first -r <ref.fa> -a <annotation.gtf> \
  -t <threads> --1st-pass
ciri -i <sample2>.bam -o <sample2>.first -r <ref.fa> -a <annotation.gtf> \
  -t <threads> --1st-pass

ciri-merge -i <sample1>.first.out <sample2>.first.out -o cohort.bed

ciri -i <sample1>.bam -o <sample1>.second -r <ref.fa> -a <annotation.gtf> \
  -t <threads> --2nd-pass --circ cohort.bed
ciri -i <sample2>.bam -o <sample2>.second -r <ref.fa> -a <annotation.gtf> \
  -t <threads> --2nd-pass --circ cohort.bed

printf "sample1\t<sample1>.second\nsample2\t<sample2>.second\n" > sample_list.tsv
ciri-assemble -i sample_list.tsv -o merged -r <ref.fa> -a <annotation.gtf> -t <threads>
```

- `sample_list.tsv` is headerless with `sample_id<TAB>prefix`;
  `ciri-assemble` derives `<prefix>.out` and `<prefix>.segments` from the
  prefix column.
- `-t 0` selects the automatic thread count.
- `ciri-assemble` writes the cohort matrices `<merged>.bsj.tsv`,
  `<merged>.ratio.tsv`, `<merged>.usage.tsv`, and `<merged>.switching.tsv`
  under the merged output prefix.
