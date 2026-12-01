#!/usr/bin/env python3
"""Expand a ciri-assemble matrix.zarr store and optionally diff it against
the retired dense TSV writers.

Position in the workflow: validation/audit tool for the --zarr output
contract (2026-12-01). Reads the Zarr v2 CSR layout directly (chunk files +
.zarray metadata, zstd compressed) so the check needs nothing but numpy and
zstandard - no zarr/scanpy stack required on the validation host.

Usage:
  python scripts/ciri_matrix_zarr_check.py --store merged.matrix.zarr \
      [--bsj merged.bsj.tsv] [--ratio merged.ratio.tsv] \
      [--usage merged.isoforms.usage.tsv]

Comparison contract (docs/07 matrix.zarr section):
  - bsj cells compare exactly (integer counts); absent cell == "0".
  - bsj/ratio: absent store cells match numeric-zero TSV cells - the user
    contract stores ratio zero as absent, so absence and 0 are the same
    value. Non-absent ratio cells compare within --ratio-tolerance (default
    2e-6) because the store keeps f32 precision while the TSV prints {:.6}
    rounded text.
  - usage cells: absent ("NA", not measured) and stored zero (measured but
    not assigned) are DISTINCT states and must match the TSV exactly in
    kind; numeric cells compare within --usage-tolerance (default 2e-4)
    against {:.4} text. Stored zeros are meaningful and are NOT eliminated.

Exit code is non-zero on any mismatch, so the script can gate pipelines.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

try:
    import zstandard
except ImportError:  # pragma: no cover - environment guard
    sys.exit("zstandard is required: pip install zstandard")


def read_zarr_array(array_dir: Path) -> np.ndarray:
    """Reads one Zarr v2 1-D array into a numpy vector."""
    meta = json.loads((array_dir / ".zarray").read_text())
    assert meta["zarr_format"] == 2, "only Zarr v2 stores are supported"
    assert meta["compressor"] == {"id": "zstd", "level": 3}, meta["compressor"]
    dtype = np.dtype(meta["dtype"])
    chunks = meta["chunks"][0]
    shape = meta["shape"][0]
    parts = []
    # Chunk files are "0", "1", ... in creation order; the last chunk may be
    # partial, so decode every file present and clip to the logical shape.
    chunk_paths = sorted(
        (p for p in array_dir.iterdir() if p.name.isdigit()),
        key=lambda p: int(p.name),
    )
    for path in chunk_paths:
        # The Rust writer uses streaming zstd frames without an embedded
        # content size, so decompress() (which requires it) cannot be used;
        # decompressobj handles streaming frames.
        raw = zstandard.ZstdDecompressor().decompressobj().decompress(path.read_bytes())
        parts.append(np.frombuffer(raw, dtype=dtype))
    if parts:
        arr = np.concatenate(parts)
    else:
        arr = np.empty(0, dtype=dtype)
    assert len(arr) == shape, f"{array_dir}: decoded {len(arr)} != shape {shape}"
    return arr


def read_samples(store: Path) -> list:
    return (store / "samples.tsv").read_text().splitlines()[1:]


def tsv_cells(path: Path) -> list:
    return [line.split("\t") for line in path.read_text().splitlines()]


def check_matrix(store: Path, group: str, ref_path, absent: str,
                 tol: float, exact: bool, samples: list) -> bool:
    """Diffs one CSR group against its reference TSV. Returns True on match.

    Streams the reference row by row and looks each row's entries up through
    its indptr slice - never materializes the dense matrix, so the checker
    itself stays usable at 5000-sample scale (O(nnz) memory, one samples.tsv
    read for the whole store)."""
    data = read_zarr_array(store / group / "data")
    indices = read_zarr_array(store / group / "indices")
    indptr = read_zarr_array(store / group / "indptr")
    ref = tsv_cells(Path(ref_path))
    ok = True
    header = ["circRNA_id" if group != "isoform_usage" else "isoform_id"]
    header += samples
    if ref[0] != header:
        print(f"[{group}] HEADER MISMATCH: store {header} vs tsv {ref[0]}")
        ok = False
    if len(ref) - 1 != len(indptr) - 1:
        print(f"[{group}] ROW COUNT MISMATCH: tsv {len(ref) - 1} "
              f"vs store {len(indptr) - 1}")
        return False
    max_diff = 0.0
    for row, ref_cells in enumerate(ref[1:]):
        start, end = int(indptr[row]), int(indptr[row + 1])
        if len(ref_cells) - 1 != len(samples):
            print(f"[{group}] row {row}: column count mismatch")
            ok = False
            continue
        by_col = dict(zip(indices[start:end].tolist(),
                          data[start:end].tolist()))
        for col, cell in enumerate(ref_cells[1:]):
            stored = col in by_col
            if group == "isoform_usage":
                # NA is a distinct state from stored zero: kind must match
                # exactly before any numeric comparison.
                if stored != (cell != absent):
                    print(f"[{group}] cell {row},{col}: store "
                          f"{'entry' if stored else absent} vs tsv {cell}")
                    ok = False
                    continue
                if not stored:
                    continue
                diff = abs(float(by_col[col]) - float(cell))
                max_diff = max(max_diff, diff)
                if diff > tol:
                    print(f"[{group}] cell {row},{col}: "
                          f"{by_col[col]} vs {cell} (diff {diff})")
                    ok = False
            else:
                # Numeric matrices: absent and 0 are the same value (the user
                # contract stores ratio zero as absent).
                got_val = float(by_col.get(col, 0.0))
                cell_val = float(cell)
                if exact:
                    if int(got_val) != int(cell_val):
                        print(f"[{group}] cell {row},{col}: "
                              f"{got_val} vs {cell_val}")
                        ok = False
                else:
                    diff = abs(got_val - cell_val)
                    max_diff = max(max_diff, diff)
                    if diff > tol:
                        print(f"[{group}] cell {row},{col}: "
                              f"{got_val} vs {cell_val} (diff {diff})")
                        ok = False
    nnz = len(data)
    total = (len(indptr) - 1) * len(samples) if samples else 0
    sparsity = 1.0 - nnz / total if total else 0.0
    status = "OK" if ok else "MISMATCH"
    extra = f" (max float diff {max_diff:.3g})" if not exact else ""
    print(f"[{group}] {status}: {len(indptr) - 1} rows, nnz {nnz}, "
          f"sparsity {sparsity:.4f}{extra}")
    return ok


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--store", required=True, help="<prefix>.matrix.zarr directory")
    parser.add_argument("--bsj", help="reference <prefix>.bsj.tsv")
    parser.add_argument("--ratio", help="reference <prefix>.ratio.tsv")
    parser.add_argument("--usage", help="reference <prefix>.isoforms.usage.tsv")
    parser.add_argument("--ratio-tolerance", type=float, default=2e-6)
    parser.add_argument("--usage-tolerance", type=float, default=2e-4)
    args = parser.parse_args()

    store = Path(args.store)
    # One samples.tsv read for the whole store (the old per-row re-read made
    # 883-sample validation do one file read per matrix row).
    samples = read_samples(store)
    ok = True
    if args.bsj:
        ok &= check_matrix(store, "bsj", args.bsj, "0", 0.0,
                           exact=True, samples=samples)
    if args.ratio:
        ok &= check_matrix(store, "ratio", args.ratio, "0",
                           args.ratio_tolerance, exact=False, samples=samples)
    if args.usage:
        ok &= check_matrix(store, "isoform_usage", args.usage, "NA",
                           args.usage_tolerance, exact=False, samples=samples)
    if not (args.bsj or args.ratio or args.usage):
        # Metadata-only audit: row counts + sparsity without a diff.
        for group in ("bsj", "ratio", "isoform_usage"):
            data = read_zarr_array(store / group / "data")
            indptr = read_zarr_array(store / group / "indptr")
            print(f"[{group}] rows {len(indptr) - 1}, nnz {len(data)}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
