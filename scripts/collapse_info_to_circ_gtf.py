#!/usr/bin/env python3
"""Convert CIRI-long collapse.info circular isoforms into a simulator circ GTF.

collapse.info is GTF-like but its `isoform` attribute carries one or more
pipe-separated exon chains per locus, which the ciri-simulator `--ciri-long`
mode cannot consume directly. This converter rewrites each passing row into the
simulator contract: one `transcript` + `exon` block per circular isoform, keyed
by `gene_id` (circ locus) and a unique `transcript_id`.

Splice-site filtering follows the recognition contract of CIRI-toolkit:

- BSJ motifs without `*` are annotated (known) splice sites; motif `None` and
  special class `lariat` are excluded because they are not AG/GT-style pairs.
- `AG-GT*` marks novel coordinates with the canonical AG-GT dinucleotides and
  is kept because BWA-based detection can still recognize such BSJs.
- All other starred motifs are dropped.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

# Canonical splice-site dinucleotide pairs accepted for known (non-starred) BSJs
# when --require-canonical-known is requested.
CANONICAL_KNOWN_MOTIFS = {"AG-GT", "AG-GC", "AC-AT", "AT-AC"}
EXCLUDED_KNOWN_MOTIFS = {"None", "lariat"}
ATTR_RE = re.compile(r'(\S+) "([^"]*)"')


@dataclass
class Row:
    """One parsed collapse.info record ready for filtering."""

    chrom: str
    start: int
    end: int
    strand: str
    junction_reads: int
    attrs: dict[str, str]
    chains: list[list[tuple[int, int]]]


def parse_attrs(attribute_text: str) -> dict[str, str]:
    """Parses the collapse.info trailing attribute column."""
    return dict(ATTR_RE.findall(attribute_text))


def parse_chains(isoform_text: str) -> list[list[tuple[int, int]]]:
    """Parses pipe-separated exon chains into genomic interval lists."""
    chains: list[list[tuple[int, int]]] = []
    for chain_text in isoform_text.split("|"):
        exons = []
        for token in chain_text.split(","):
            start_text, end_text = token.split("-")
            exons.append((int(start_text), int(end_text)))
        chains.append(exons)
    return chains


def chain_is_ascending(exons: list[tuple[int, int]]) -> bool:
    """Checks that one exon chain is genomic ascending and non-overlapping."""
    return all(
        later[0] > earlier[1] for earlier, later in zip(exons, exons[1:])
    )


def passes_splice_filter(motif: str, require_canonical_known: bool) -> bool:
    """Applies the known-splice-site / novel-AG-GT acceptance rule."""
    if motif == "AG-GT*":
        return True
    if "*" in motif:
        return False
    if motif in EXCLUDED_KNOWN_MOTIFS:
        return False
    if require_canonical_known and motif not in CANONICAL_KNOWN_MOTIFS:
        return False
    return True


def gtf_escape(value: str) -> str:
    """Strips characters that would break double-quoted GTF attributes."""
    return value.replace('"', "").replace(";", "")


def emit_isoform(
    out,
    chrom: str,
    strand: str,
    gene_id: str,
    transcript_id: str,
    exons: list[tuple[int, int]],
    attrs: dict[str, str],
) -> None:
    """Writes one transcript + exon block in the simulator circ GTF contract."""
    chain_start = exons[0][0]
    chain_end = exons[-1][1]
    shared = (
        f'gene_id "{gtf_escape(gene_id)}"; transcript_id "{gtf_escape(transcript_id)}";'
    )
    audit = []
    for key in ("bsj_reads", "splice_site", "circ_type", "circ_len", "source_gene_id"):
        value = attrs.get(key)
        if value:
            audit.append(f'{key} "{gtf_escape(value)}";')
    attributes = shared + ("" if not audit else " " + " ".join(audit))
    out.write(
        f"{chrom}\tCIRI-long\ttranscript\t{chain_start}\t{chain_end}\t.\t{strand}\t.\t{attributes}\n"
    )
    for exon_number, (exon_start, exon_end) in enumerate(exons, start=1):
        out.write(
            f"{chrom}\tCIRI-long\texon\t{exon_start}\t{exon_end}\t.\t{strand}\t.\t{attributes} exon_number \"{exon_number}\";\n"
        )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Convert CIRI-long collapse.info into a ciri-simulator --ciri-long GTF"
    )
    parser.add_argument("--collapse-info", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--min-bsj-reads",
        type=int,
        default=2,
        help="minimum junction-read count (column 6) to keep a locus",
    )
    parser.add_argument(
        "--chrom",
        default=None,
        help="optional chromosome filter, for example chr1",
    )
    parser.add_argument(
        "--require-canonical-known",
        action="store_true",
        help="restrict known (non-starred) BSJs to canonical AG-GT/AG-GC/AC-AT/AT-AC motifs",
    )
    args = parser.parse_args()

    stats: Counter[str] = Counter()
    with args.collapse_info.open("r", encoding="utf-8") as handle, args.out.open(
        "w", encoding="utf-8"
    ) as out:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            stats["rows_in"] += 1
            fields = line.split("\t")
            if len(fields) < 9:
                stats["rows_malformed"] += 1
                continue
            chrom = fields[0]
            if args.chrom and chrom != args.chrom:
                stats["rows_other_chrom"] += 1
                continue
            strand = fields[6]
            junction_reads = int(fields[5])
            attrs = parse_attrs(fields[8])
            # The junction-read count lives in column 6, not in the attribute
            # column, so it is materialized as the `bsj_reads` audit attribute
            # consumed (but currently only carried through) by --ciri-long mode.
            attrs["bsj_reads"] = str(junction_reads)
            motif = (attrs.get("splice_site") or "None").split("|", 1)[0]
            if not passes_splice_filter(motif, args.require_canonical_known):
                stats["rows_splice_filtered"] += 1
                continue
            if junction_reads < args.min_bsj_reads:
                stats["rows_low_bsj_reads"] += 1
                continue
            isoform_text = attrs.get("isoform")
            if not isoform_text:
                stats["rows_missing_isoform"] += 1
                continue
            try:
                chains = parse_chains(isoform_text)
            except (ValueError, IndexError):
                stats["rows_bad_isoform"] += 1
                continue
            chains_ok = True
            for exons in chains:
                exons.sort()
                if not chain_is_ascending(exons):
                    chains_ok = False
                    break
                if exons[0][0] <= 0:
                    chains_ok = False
                    break
            reported_len = attrs.get("circ_len")
            if chains_ok and reported_len:
                chain_len = sum(end - start + 1 for start, end in chains[0])
                if chain_len != int(reported_len):
                    chains_ok = False
            if not chains_ok:
                stats["rows_invalid_chain"] += 1
                continue
            stats["loci_kept"] += 1
            stats["isoforms_kept"] += len(chains)
            circ_id = attrs.get("circ_id") or f"{chrom}:{fields[3]}-{fields[4]}"
            for iso_idx, exons in enumerate(chains, start=1):
                transcript_id = f"{circ_id}.iso{iso_idx}"
                emit_isoform(
                    out, chrom, strand, circ_id, transcript_id, exons, attrs
                )

    # format_map keeps Counter semantics so never-incremented counters still
    # print as 0 instead of raising KeyError on the summary line.
    sys.stderr.write(
        "collapse.info conversion: rows_in={rows_in} loci_kept={loci_kept} "
        "isoforms_kept={isoforms_kept} splice_filtered={rows_splice_filtered} "
        "low_bsj_reads={rows_low_bsj_reads} other_chrom={rows_other_chrom} "
        "malformed={rows_malformed} bad_isoform={rows_bad_isoform} "
        "invalid_chain={rows_invalid_chain}\n".format_map(stats)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
