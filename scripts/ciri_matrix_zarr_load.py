#!/usr/bin/env python3
"""Load a `ciri-assemble --zarr` matrix store into pandas/scipy for analysis.

`ciri-assemble --zarr` writes `<prefix>.matrix.zarr`: three scipy-style CSR
matrices (`bsj`, `ratio`, `isoform_usage`) plus three feature tables
(`circRNA.tsv`, `isoforms.tsv`, `samples.tsv`). This module wraps that store
with the absent-cell semantics applied, so analyses can work with plain
pandas objects:

- `bsj` / `ratio`: an absent cell means 0 (the sample has no BSJ reads at
  the locus); densifying fills absent cells with 0.
- `isoform_usage`: an absent cell means NA (the sample had no BSJ
  observations at the locus, i.e. usage was not measured) and becomes NaN on
  densify; a *stored* 0.0 means measured but EM assigned no reads to that
  isoform. Stored zeros are meaningful - never drop them as if they were
  absent.

Typical use:

    from ciri_matrix_zarr_load import CircMatrixStore
    store = CircMatrixStore("merged.matrix.zarr")
    print(store.summary())
    bsj_df = store.bsj(dense=True)        # DataFrame: rows = circRNA.tsv order
    usage_df = store.usage(dense=True)    # DataFrame: NaN = not measured
    per_sample = store.detection_counts() # loci with BSJ reads, per sample

Store contract: `<prefix>.matrix.zarr/.zattrs` declares `schema` and
`schema_version`. The constructor refuses any other schema or version before
it reads a matrix, so a store written by an incompatible `ciri-assemble`
fails with one explicit message instead of a shape or key error deep in the
CSR decode. A reader-visible layout change must bump
`MATRIX_SCHEMA_VERSION` in `src/matrix_zarr.rs` and
`SUPPORTED_SCHEMA_VERSION` here in the same change.

Dependencies: `numpy`, `pandas`, `scipy`, `zarr` (pip install zarr numpy
scipy pandas).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import zarr
from scipy.sparse import csr_matrix

# Densifying a 5000-sample usage matrix materializes billions of cells; the
# dense convenience path refuses beyond this guard so a typo cannot silently
# allocate tens of GB. Sparse access is unaffected.
DENSE_CELL_LIMIT = 2_000_000_000



# `.zattrs` handshake with `src/matrix_zarr.rs` (MATRIX_SCHEMA /
# MATRIX_SCHEMA_VERSION). The version only moves on reader-breaking changes.
SUPPORTED_SCHEMA = "ciri.matrix"
SUPPORTED_SCHEMA_VERSION = 1


def _read_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


class UnsupportedStoreError(ValueError):
    """The store is not a CIRI matrix store, or uses a schema version this
    loader cannot read."""


class CircMatrixStore:
    """Reader for one `<prefix>.matrix.zarr` directory."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        # The handshake reads `.zattrs` directly, before the group is opened:
        # `zarr.open_group` reports a directory that is not a group at all as
        # "group not found at path ''", which says nothing about the cause.
        self._check_schema(self._read_store_attrs())
        self.group = zarr.open_group(str(self.path), mode="r")
        self.samples = _read_samples(self.path)
        self.circ = _read_table(self.path / "circRNA.tsv")
        self.isoforms = _read_table(self.path / "isoforms.tsv")

    def _read_store_attrs(self) -> dict:
        """Returns the parsed `.zattrs` object; `{}` when the file is absent.

        A file that exists but is not a JSON object is reported as an
        unsupported store rather than passed to zarr, whose attribute loader
        would raise a lower-level parse error.
        """
        attrs_path = self.path / ".zattrs"
        try:
            with attrs_path.open(encoding="utf-8") as handle:
                attrs = json.load(handle)
        except FileNotFoundError:
            return {}
        except (OSError, json.JSONDecodeError) as exc:
            raise UnsupportedStoreError(
                f"{self.path}: .zattrs cannot be read as JSON ({exc})"
            ) from exc
        if not isinstance(attrs, dict):
            raise UnsupportedStoreError(
                f"{self.path}: .zattrs must be a JSON object, "
                f"got {type(attrs).__name__}"
            )
        return attrs

    def _check_schema(self, attrs: dict) -> None:
        """Validates the `.zattrs` schema handshake before any array is read.

        Runs first so a foreign directory, a store from another tool, or a
        newer incompatible store reports the actual cause instead of failing
        later on a missing group or a misinterpreted CSR array.
        """
        schema = attrs.get("schema")
        version = attrs.get("schema_version")
        if schema != SUPPORTED_SCHEMA:
            raise UnsupportedStoreError(
                f"{self.path} is not a CIRI matrix store: .zattrs schema="
                f"{schema!r}, expected {SUPPORTED_SCHEMA!r}"
            )
        if isinstance(version, bool) or version != SUPPORTED_SCHEMA_VERSION:
            newer = (
                isinstance(version, int)
                and not isinstance(version, bool)
                and version > SUPPORTED_SCHEMA_VERSION
            )
            remedy = (
                "the store was written by a newer ciri-assemble; update this "
                "loader to match that toolkit version"
                if newer
                else "re-run ciri-assemble with the current toolkit or use "
                "the loader shipped with the toolkit that wrote the store"
            )
            raise UnsupportedStoreError(
                f"{self.path} uses {schema} schema_version={version!r}, but "
                f"this loader supports {SUPPORTED_SCHEMA_VERSION}: {remedy}"
            )

    def _csr(self, group: str) -> csr_matrix:
        data = np.asarray(self.group[f"{group}/data"])
        indices = np.asarray(self.group[f"{group}/indices"])
        indptr = np.asarray(self.group[f"{group}/indptr"])
        shape = (len(indptr) - 1, len(self.samples))
        return csr_matrix((data, indices, indptr), shape=shape)

    def bsj(self, dense: bool = False) -> pd.DataFrame | csr_matrix:
        """BSJ read counts. Absent cells mean 0 (no BSJ reads detected)."""
        matrix = self._csr("bsj")
        if not dense:
            return matrix
        return pd.DataFrame(
            matrix.toarray(), index=self.circ.circRNA_id, columns=self.samples
        )

    def ratio(self, dense: bool = False) -> pd.DataFrame | csr_matrix:
        """Junction-read ratios. Absent cells mean 0 (no BSJ reads detected)."""
        matrix = self._csr("ratio")
        if not dense:
            return matrix
        return pd.DataFrame(
            matrix.toarray(), index=self.circ.circRNA_id, columns=self.samples
        )

    def usage(self, dense: bool = False) -> pd.DataFrame | csr_matrix:
        """EM usage. Absent cells mean NA (not measured, becomes NaN on
        densify); stored 0.0 means measured but unassigned and survives as
        0.0 - the two states stay distinguishable after densify."""
        matrix = self._csr("isoform_usage")
        if not dense:
            return matrix
        dense_cells = len(self.samples) * matrix.shape[0]
        if dense_cells > DENSE_CELL_LIMIT:
            raise ValueError(
                f"densifying {dense_cells} cells exceeds the "
                f"{DENSE_CELL_LIMIT}-cell guard; keep the matrix sparse or "
                "filter loci/samples first"
            )
        arr = matrix.toarray().astype(np.float64)
        # toarray cannot tell a stored 0.0 from an absent cell (both decode
        # as 0.0), so mark the stored positions from the COO structure and
        # stamp exactly the absent ones with NaN.
        stored = np.zeros(arr.shape, dtype=bool)
        coo = matrix.tocoo()
        stored[coo.row, coo.col] = True
        arr[~stored] = np.nan
        return pd.DataFrame(arr, index=self.isoforms.isoform_id, columns=self.samples)

    def detection_counts(self) -> pd.Series:
        """Number of loci with BSJ reads, per sample. Stored bsj entries are
        positive by construction, so the per-column nnz is the detection
        count."""
        detected = np.asarray(self._csr("bsj").getnnz(axis=0))
        return pd.Series(detected, index=self.samples, name="detected_loci")

    def locus_bsj_totals(self) -> pd.Series:
        """BSJ reads summed across samples, per locus."""
        totals = np.asarray(self._csr("bsj").sum(axis=1)).astype(np.int64).ravel()
        return pd.Series(
            totals, index=self.circ.circRNA_id[: len(totals)], name="bsj_reads_total"
        )

    def summary(self) -> str:
        """Human-readable store overview (rows / nnz / sparsity per matrix)."""
        parts = [f"store: {self.path}", f"samples: {len(self.samples)}"]
        for group, rows in (
            ("bsj", len(self.circ)),
            ("ratio", len(self.circ)),
            ("isoform_usage", len(self.isoforms)),
        ):
            nnz = int(np.asarray(self.group[f"{group}/data"]).shape[0])
            total = rows * len(self.samples)
            sparsity = 1.0 - nnz / total if total else 0.0
            parts.append(f"{group}: {rows} rows, nnz {nnz}, sparsity {sparsity:.4f}")
        return "\n".join(parts)


def _read_samples(path: Path) -> list:
    return [s.strip() for s in (path / "samples.tsv").read_text().splitlines()[1:]]


def _main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", required=True, help="<prefix>.matrix.zarr directory")
    parser.add_argument("--export-usage", help="densify isoform_usage to a TSV (NaN = not measured)")
    parser.add_argument("--export-bsj", help="densify bsj to a TSV (absent = 0)")
    parser.add_argument("--export-ratio", help="densify ratio to a TSV (absent = 0)")
    args = parser.parse_args()

    try:
        store = CircMatrixStore(args.store)
    except UnsupportedStoreError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(store.summary())

    def export(frame: pd.DataFrame, index_name: str, out: str) -> None:
        frame.index.name = index_name
        frame.columns.name = "sample"
        frame.to_csv(out, sep="\t")
        print(f"wrote {out}")

    if args.export_usage:
        export(store.usage(dense=True), "isoform_id", args.export_usage)
    if args.export_bsj:
        export(store.bsj(dense=True), "circRNA_id", args.export_bsj)
    if args.export_ratio:
        export(store.ratio(dense=True), "circRNA_id", args.export_ratio)
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
