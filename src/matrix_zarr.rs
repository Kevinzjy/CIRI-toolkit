//! Streaming Zarr v2 CSR matrix store writer for cohort quantification.
//!
//! Position in the pipeline: `ciri-assemble` final output stage. With
//! `--zarr`, this module replaces the dense `<prefix>.bsj.tsv`,
//! `<prefix>.ratio.tsv` and `<prefix>.isoforms.usage.tsv` writers with one
//! chunked sparse store `<prefix>.matrix.zarr` (user decision, 2026-12-01).
//!
//! Why a hand-written Zarr v2 layout instead of the `zarrs` crate: the store
//! is a fixed, small schema (three 1-D CSR arrays per matrix group) and the
//! writers must stream rows from bin/bounded working sets without ever
//! materializing the dense matrix (docs/03: large sidecars use bounded
//! streaming, never full-matrix residency). Owning the chunker keeps the
//! write path allocation-bounded and dependency-light; v2 is chosen over v3
//! because the Python/scipy/anndata ecosystem reads it everywhere.
//!
//! Why CSR (row-major) and not CSC: rows are loci/isoforms in the exact order
//! of the retired TSVs, and phase-3 consumption (per-locus usage slices for
//! switching) is row-major. Column statistics scan the whole store, which is
//! cheap at cohort sparsity (>99.5% absent cells).
//!
//! Semantics contract (mirrored in `.zattrs`, user contract 2026-12-01):
//! - `bsj` / `ratio`: an absent cell means 0 (the sample has no BSJ reads at
//!   the locus); readers fill absent cells with 0.
//! - `isoform_usage`: an absent cell means NA (the sample had no BSJ
//!   observations at the locus, i.e. not measured); a STORED 0.0 means
//!   measured but EM assigned no reads. Explicit zeros are therefore
//!   meaningful - downstream code must not call `eliminate_zeros()`.
//!
//! Schema handshake: `.zattrs` carries `"schema": "ciri.matrix"` and an
//! integer `"schema_version"` (`MATRIX_SCHEMA` / `MATRIX_SCHEMA_VERSION`).
//! `scripts/ciri_matrix_zarr_load.py` rejects any other value before it
//! reads a matrix, which is what makes a later incompatible layout change
//! safe to ship: bump the integer and older readers stop with one clear
//! message instead of misreading the arrays.
//!
//! Memory bounds: every array is appended in fixed-size chunk buffers
//! (`DATA_CHUNK_ENTRIES` / `INDPTR_CHUNK_ROWS`); the only caller-side working
//! set is the per-row-block CSR reorder buffer in `ciri_as.rs`, which is
//! bounded by one row block of nonzeros (batch-2 bin working-set philosophy).

use std::fs;
use std::path::{Path, PathBuf};

use anyhow::Result;

/// Zarr v2 format marker written to `.zgroup` / `.zarray`.
const ZARR_FORMAT_V2: u32 = 2;
/// zstd compression level for chunk files. Level 3 is the zstd default and
/// plenty for sparse count data; higher levels only grow CPU time at cohort
/// scale without useful ratio gains on run-length zero-heavy chunks.
const ZSTD_LEVEL: i32 = 3;
/// Max entries per `data` / `indices` chunk. ~8 MiB per chunk at 4-byte
/// elements keeps individual chunk files in the "fast open/decode" range for
/// zarr-python while amortizing compression and filesystem overhead.
pub(crate) const DATA_CHUNK_ENTRIES: usize = 2_000_000;
/// Rows per `indptr` chunk (512 KiB at i64). Kept independent of the data
/// chunk size: Zarr v2 chunks each array independently, and row blocks in
/// `ciri_as.rs` flush many indptr values per genomic block.
pub(crate) const INDPTR_CHUNK_ROWS: usize = 65_536;

/// Element codec for one CSR value array (`data`), plus the i64 `indptr`
/// elements. Small-endian dtype strings follow the Zarr v2 / NumPy convention
/// so zarr-python maps them to numpy dtypes without extra filters.
pub(crate) trait ZarrElem: Copy {
    /// Zarr v2 dtype descriptor (`<i4` int32, `<f4` float32, `<i8` int64).
    const DTYPE: &'static str;
    /// Zarr v2 `fill_value` JSON literal. Stored cells never rely on the
    /// fill value (every stored entry is written), so 0/0.0 are safe sentinels.
    const FILL_VALUE: &'static str;
    const ELEM_SIZE: usize;
    /// Appends the little-endian encoding straight into the chunk staging
    /// buffer. Taking the buffer instead of returning a fixed array keeps the
    /// per-entry hot path allocation-free (cohort nnz is tens of millions at
    /// 5000-sample scale, so one temporary per entry would dominate).
    fn append_le(self, buf: &mut Vec<u8>);

    /// Neutral element for the block reorder buffer in `ciri_as.rs`, which
    /// pre-sizes its staging vectors to the block's nonzero count and then
    /// overwrites slots by position (unused slots only occur when the count
    /// pass and fill pass disagree, which would be an invariant break).
    fn zero() -> Self;
}

impl ZarrElem for i32 {
    const DTYPE: &'static str = "<i4";
    const FILL_VALUE: &'static str = "0";
    const ELEM_SIZE: usize = 4;
    fn append_le(self, buf: &mut Vec<u8>) {
        buf.extend_from_slice(&i32::to_le_bytes(self));
    }

    fn zero() -> Self {
        0
    }
}

impl ZarrElem for f32 {
    const DTYPE: &'static str = "<f4";
    const FILL_VALUE: &'static str = "0.0";
    const ELEM_SIZE: usize = 4;
    fn append_le(self, buf: &mut Vec<u8>) {
        buf.extend_from_slice(&f32::to_le_bytes(self));
    }

    fn zero() -> Self {
        0.0
    }
}

impl ZarrElem for i64 {
    const DTYPE: &'static str = "<i8";
    const FILL_VALUE: &'static str = "0";
    const ELEM_SIZE: usize = 8;
    fn append_le(self, buf: &mut Vec<u8>) {
        buf.extend_from_slice(&i64::to_le_bytes(self));
    }

    fn zero() -> Self {
        0
    }
}

/// One append-only Zarr v2 1-D array.
///
/// Elements are buffered until a full chunk is available, then zstd-compressed
/// and written as chunk file `"<index>"` (v2 1-D chunk keys carry a single
/// index). The `.zarray` metadata is written last by [`Self::finish`] because
/// the final shape (total element count) is only known once the caller has
/// appended everything; a partial store without `.zarray` is never readable,
/// which keeps crash-interrupted runs from publishing corrupt stores.
struct StreamingZarrArray {
    dir: PathBuf,
    dtype: &'static str,
    fill_value: &'static str,
    elem_size: usize,
    chunk_elems: usize,
    /// Reused chunk staging buffer; `clear()` keeps the capacity so block
    /// loops do not re-allocate MB-scale buffers per chunk.
    buf: Vec<u8>,
    chunk_index: usize,
    total_elems: u64,
}

impl StreamingZarrArray {
    fn create(
        parent: &Path,
        name: &str,
        dtype: &'static str,
        fill_value: &'static str,
        elem_size: usize,
        chunk_elems: usize,
    ) -> Result<Self> {
        let dir = parent.join(name);
        fs::create_dir_all(&dir)?;
        Ok(Self {
            dir,
            dtype,
            fill_value,
            elem_size,
            chunk_elems,
            buf: Vec::with_capacity(chunk_elems * elem_size),
            chunk_index: 0,
            total_elems: 0,
        })
    }

    /// Appends one little-endian element and flushes a chunk as soon as the
    /// staging buffer is full. Flushing eagerly (not lazily at finish) is what
    /// bounds writer memory to a single chunk regardless of matrix size.
    fn push_slice(&mut self, bytes: &[u8]) -> Result<()> {
        debug_assert_eq!(bytes.len(), self.elem_size);
        self.buf.extend_from_slice(bytes);
        self.total_elems += 1;
        if self.buf.len() >= self.chunk_elems * self.elem_size {
            self.flush_chunk()?;
        }
        Ok(())
    }

    fn flush_chunk(&mut self) -> Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        // bulk::compress (one-shot) writes the content size into the zstd
        // frame header, which numcodecs/zstd-python require to decode; the
        // streaming encoder omits it and would produce chunks the standard
        // zarr stack cannot read (caught by the python loader on the 883
        // store, 2026-12-01).
        // Zarr v2 requires every chunk file to decode to the full declared
        // chunk length, so a partial tail chunk is zero-padded up to the
        // grid size before compression; readers clip the tail to the array
        // shape and the padded zeros never surface in the logical array.
        debug_assert!(self.buf.len() <= self.chunk_elems * self.elem_size);
        self.buf.resize(self.chunk_elems * self.elem_size, 0);
        let compressed = zstd::bulk::compress(&self.buf[..], ZSTD_LEVEL)?;
        // Zarr v2 chunk key for a 1-D array is the bare chunk index.
        fs::write(self.dir.join(self.chunk_index.to_string()), compressed)?;
        self.chunk_index += 1;
        self.buf.clear();
        Ok(())
    }

    /// Flushes the tail chunk and publishes `.zarray`. The chunk grid stays
    /// `chunk_elems` even when it exceeds `shape`: Zarr v2 allows oversized
    /// chunk shapes, and zarr-python clips them on read, which keeps the grid
    /// identical for empty and non-empty stores.
    fn finish(mut self, shape_elems: u64) -> Result<()> {
        debug_assert_eq!(self.total_elems, shape_elems);
        self.flush_chunk()?;
        let meta = format!(
            "{{\"zarr_format\":{},\"shape\":[{}],\"chunks\":[{}],\"dtype\":\"{}\",\"compressor\":{{\"id\":\"zstd\",\"level\":{}}},\"fill_value\":{},\"order\":\"C\",\"filters\":null}}",
            ZARR_FORMAT_V2, shape_elems, self.chunk_elems, self.dtype, ZSTD_LEVEL, self.fill_value
        );
        fs::write(self.dir.join(".zarray"), meta)?;
        Ok(())
    }
}

/// CSR (data/indices/indptr) writer for one matrix group.
///
/// Contract for callers: entries must arrive in row-major order (ascending
/// row, ascending column within a row - the scipy CSR convention). The
/// leading indptr 0 sentinel is written at creation; callers then push one
/// end offset per row (global nonzero count after that row), giving exactly
/// `rows + 1` values. The writer stays dumb on purpose:
/// the two call sites have different natural iteration orders (usage rows
/// stream per-row; bsj/ratio rows come out of a block reorder buffer), and a
/// row-begin/end API would force one of them into a mismatched shape.
pub(crate) struct CsrZarrMatrixWriter<T: ZarrElem> {
    data: StreamingZarrArray,
    indices: StreamingZarrArray,
    indptr: StreamingZarrArray,
    nnz: u64,
    rows: u64,
    _marker: std::marker::PhantomData<T>,
}

impl<T: ZarrElem> CsrZarrMatrixWriter<T> {
    fn create(root: &Path, name: &str) -> Result<Self> {
        let mut indptr = StreamingZarrArray::create(
            root,
            &format!("{name}/indptr"),
            "<i8",
            "0",
            8,
            INDPTR_CHUNK_ROWS,
        )?;
        // CSR indptr opens with a leading 0 (row 0 starts at nnz 0). Callers
        // then push one end offset per row, which yields exactly rows + 1
        // values without every call site having to remember the sentinel.
        indptr.push_slice(&0i64.to_le_bytes())?;
        Ok(Self {
            data: StreamingZarrArray::create(
                root,
                &format!("{name}/data"),
                T::DTYPE,
                T::FILL_VALUE,
                T::ELEM_SIZE,
                DATA_CHUNK_ENTRIES,
            )?,
            indices: StreamingZarrArray::create(
                root,
                &format!("{name}/indices"),
                "<i4",
                "0",
                4,
                DATA_CHUNK_ENTRIES,
            )?,
            indptr,
            nnz: 0,
            rows: 0,
            _marker: std::marker::PhantomData,
        })
    }

    /// Appends one CSR entry. Column indices are stored as i32 (dtype `<i4`);
    /// sample counts stay far below i32::MAX, and a signed dtype keeps
    /// scipy/anndata readers on their native integer path.
    pub(crate) fn push_entry(&mut self, col: u32, value: T) -> Result<()> {
        // value.append_le writes straight into the staging buffer; keeping
        // the data hot path allocation-free matters because nnz dominates
        // cohort write volume (tens of millions at 5000 samples).
        value.append_le(&mut self.data.buf);
        self.data.total_elems += 1;
        if self.data.buf.len() >= self.data.chunk_elems * self.data.elem_size {
            self.data.flush_chunk()?;
        }
        self.indices.push_slice(&(col as i32).to_le_bytes())?;
        self.nnz += 1;
        Ok(())
    }

    /// Appends the end offset of the current row (nonzeros up to and
    /// including it). The leading 0 sentinel is written at creation, so
    /// callers only push one offset per row.
    pub(crate) fn push_indptr(&mut self, offset: u64) -> Result<()> {
        self.indptr.push_slice(&i64::to_le_bytes(offset as i64))?;
        self.rows += 1;
        Ok(())
    }

    /// Nonzeros appended so far; usage-row writers need it to emit indptr.
    pub(crate) fn nnz(&self) -> u64 {
        self.nnz
    }

    pub(crate) fn finish(self) -> Result<()> {
        // data/indices carry exactly nnz elements; indptr carries the leading
        // sentinel plus one end offset per row (rows + 1).
        debug_assert_eq!(self.data.total_elems, self.nnz);
        debug_assert_eq!(self.indptr.total_elems, self.rows + 1);
        // Read the totals before the moves: method receivers are evaluated
        // before arguments, so `self.data.finish(self.data.total_elems)`
        // would read a moved-out field.
        let (data_elems, indices_elems, indptr_elems) = (
            self.data.total_elems,
            self.indices.total_elems,
            self.indptr.total_elems,
        );
        self.data.finish(data_elems)?;
        self.indices.finish(indices_elems)?;
        self.indptr.finish(indptr_elems)?;
        Ok(())
    }
}

/// Root handle for one `<prefix>.matrix.zarr` store.
pub(crate) struct MatrixZarrStore {
    root: PathBuf,
}

impl MatrixZarrStore {
    /// Creates the store directory and its static group metadata
    /// (`.zgroup` + `.zattrs`). Callers pass a fresh staging directory (see
    /// `utils::StagedOutputDir`) so stale chunk files from an earlier run can
    /// never mix with the new store and failed reruns leave the previous store
    /// untouched.
    pub(crate) fn create(path: &Path) -> Result<Self> {
        fs::create_dir_all(path)?;
        fs::write(
            path.join(".zgroup"),
            format!("{{\"zarr_format\":{ZARR_FORMAT_V2}}}"),
        )?;
        fs::write(path.join(".zattrs"), matrix_store_zattrs())?;
        Ok(Self {
            root: path.to_path_buf(),
        })
    }

    /// Opens a CSR matrix group writer under the store root.
    pub(crate) fn csr_matrix<T: ZarrElem>(&self, name: &str) -> Result<CsrZarrMatrixWriter<T>> {
        CsrZarrMatrixWriter::create(&self.root, name)
    }
}

/// Machine-readable name of the store contract, written to `.zattrs` as
/// `"schema"`. Readers reject a store whose schema differs, so this string is
/// a public identifier: it is deliberately not derived from the crate name
/// or version and must not change for an existing store layout.
pub(crate) const MATRIX_SCHEMA: &str = "ciri.matrix";

/// Version of the `MATRIX_SCHEMA` contract, written to `.zattrs` as
/// `"schema_version"`.
///
/// The integer only moves when a change breaks a reader written against the
/// previous version: a renamed or retyped array, a different CSR layout,
/// new absent-cell semantics, or a new row order. Additive metadata (a new
/// documentation key, an extra optional matrix group) keeps the version so
/// stores from adjacent releases stay interchangeable. A bump must update
/// `scripts/ciri_matrix_zarr_load.py` and docs/07 in the same change, because
/// the loader refuses every version it does not know.
pub(crate) const MATRIX_SCHEMA_VERSION: u32 = 1;

/// Store-level documentation written into `.zattrs` by
/// [`matrix_store_zattrs`]. The two `@...@` tokens are the only non-JSON
/// text; every other byte is copied through unchanged, which keeps the file
/// a hand-reviewable contract document. This is the machine-readable copy of
/// the user-approved matrix contract (2026-12-01); keep it in sync with
/// docs/07 and the module docs above.
const MATRIX_STORE_ZATTRS_TEMPLATE: &str = r#"{
  "schema": "@MATRIX_SCHEMA@",
  "schema_version": @MATRIX_SCHEMA_VERSION@,
  "description": "CIRI cohort quantification matrices stored as Zarr v2 CSR sparse arrays",
  "matrices": {
    "bsj": {
      "rows": "circRNA.tsv", "cols": "samples.tsv", "dtype": "int32",
      "absent_semantics": "0 = no BSJ reads detected in this sample; fill absent cells with 0"
    },
    "ratio": {
      "rows": "circRNA.tsv", "cols": "samples.tsv", "dtype": "float32",
      "absent_semantics": "0 = no BSJ reads detected at the locus (junction ratio undefined); fill absent cells with 0"
    },
    "isoform_usage": {
      "rows": "isoforms.tsv", "cols": "samples.tsv", "dtype": "float32",
      "absent_semantics": "NA = sample has no BSJ observations at this locus (not measured); stored 0.0 = measured but EM assigned no reads to this isoform. Do NOT run eliminate_zeros - stored zeros are meaningful."
    }
  },
  "row_order": {
    "circRNA.tsv": "cohort circRNA catalog order (same row order as the retired bsj.tsv/ratio.tsv)",
    "isoforms.tsv": "usage-entry order, locus-major and EM-rank within locus (same row order as the retired isoforms.usage.tsv)"
  },
  "coordinates": "1-based inclusive, matching CIRI .out / isoforms.gtf (NOT the BEDPE 0-based convention)",
  "format": "Zarr v2, CSR data/indices/indptr, zstd level 3"
}"#;

/// Renders the `.zattrs` document for one store.
///
/// Token substitution is used instead of `format!` so the JSON braces in the
/// template stay unescaped and diffable; the result is byte-identical to the
/// hand-written literal this replaced (the release A/B compares `.zattrs`
/// byte for byte). The document is rebuilt per call because a run creates
/// exactly one store, so no caching is worth a process-wide static.
fn matrix_store_zattrs() -> String {
    MATRIX_STORE_ZATTRS_TEMPLATE
        .replace("@MATRIX_SCHEMA@", MATRIX_SCHEMA)
        .replace(
            "@MATRIX_SCHEMA_VERSION@",
            &MATRIX_SCHEMA_VERSION.to_string(),
        )
}

/// Test/validation helper: reads one Zarr v2 1-D array back into element
/// bytes. Verifies the metadata contract (zstd compressor, dtype) before
/// decoding so corrupt stores fail loudly instead of yielding silent garbage.
#[cfg(test)]
pub(crate) fn read_zarr_array_bytes(dir: &Path) -> Result<(String, Vec<u8>)> {
    use anyhow::{bail, Context};

    let meta =
        fs::read_to_string(dir.join(".zarray")).context(".zarray missing (store not finished)")?;
    let dtype = meta
        .split("\"dtype\":\"")
        .nth(1)
        .and_then(|rest| rest.split('"').next())
        .map(str::to_owned)
        .context(".zarray dtype missing")?;
    if !meta.contains("\"compressor\":{\"id\":\"zstd\"") {
        bail!("unexpected compressor in .zarray: {meta}");
    }
    let elem_size = match dtype.as_str() {
        "<i4" | "<f4" => 4,
        "<i8" => 8,
        other => bail!("unsupported dtype {other}"),
    };
    let shape_elems: usize = meta
        .split("\"shape\":[")
        .nth(1)
        .and_then(|rest| rest.split(']').next())
        .and_then(|v| v.parse().ok())
        .context(".zarray shape missing")?;
    // Chunk files are "0", "1", ... in creation order; decode in order and
    // concatenate. The last chunk may be partial, so decode all files present.
    let mut names: Vec<(usize, PathBuf)> = fs::read_dir(dir)?
        .filter_map(|entry| entry.ok())
        .filter_map(|entry| {
            let name = entry.file_name();
            let name = name.to_string_lossy();
            name.parse::<usize>().ok().map(|idx| (idx, entry.path()))
        })
        .collect();
    names.sort_by_key(|(idx, _)| *idx);
    let mut bytes = Vec::new();
    for (_, path) in names {
        let compressed = fs::read(path)?;
        let decoded = zstd::decode_all(&compressed[..])?;
        if decoded.len() % elem_size != 0 {
            bail!(
                "chunk size {} is not a multiple of {elem_size}",
                decoded.len()
            );
        }
        bytes.extend_from_slice(&decoded);
    }
    // Tail chunks are zero-padded to the full grid length (Zarr v2); clip
    // the concatenation back to the logical array shape before returning.
    bytes.truncate(shape_elems * elem_size);
    Ok((dtype, bytes))
}

/// Decodes a stored array as little-endian i32 (test helper for `bsj` data).
#[cfg(test)]
pub(crate) fn read_zarr_array_i32(dir: &Path) -> Result<Vec<i32>> {
    let (dtype, bytes) = read_zarr_array_bytes(dir)?;
    debug_assert_eq!(dtype, "<i4");
    Ok(bytes
        .chunks_exact(4)
        .map(|c| i32::from_le_bytes(c.try_into().unwrap()))
        .collect())
}

/// Decodes a stored array as little-endian f32 (test helper for ratio/usage).
#[cfg(test)]
pub(crate) fn read_zarr_array_f32(dir: &Path) -> Result<Vec<f32>> {
    let (dtype, bytes) = read_zarr_array_bytes(dir)?;
    debug_assert_eq!(dtype, "<f4");
    Ok(bytes
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes(c.try_into().unwrap()))
        .collect())
}

/// Decodes a stored array as little-endian i64 (test helper for indptr).
#[cfg(test)]
pub(crate) fn read_zarr_array_i64(dir: &Path) -> Result<Vec<i64>> {
    let (dtype, bytes) = read_zarr_array_bytes(dir)?;
    debug_assert_eq!(dtype, "<i8");
    Ok(bytes
        .chunks_exact(8)
        .map(|c| i64::from_le_bytes(c.try_into().unwrap()))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `.zattrs` is the public schema handshake, so it is checked from the
    /// written file rather than from the constants: both identifiers must
    /// appear as JSON values (not as leftover template tokens), every
    /// documented matrix group must be named, and the document must stay
    /// balanced enough for a reader's JSON parser to accept it.
    #[test]
    fn store_zattrs_declare_schema_version_and_matrices() {
        let tmp = tempfile::tempdir().unwrap();
        let store_path = tmp.path().join("merged.matrix.zarr");
        MatrixZarrStore::create(&store_path).unwrap();
        let attrs = fs::read_to_string(store_path.join(".zattrs")).unwrap();
        assert!(
            attrs.contains(&format!("\"schema\": \"{MATRIX_SCHEMA}\",")),
            "{attrs}"
        );
        assert!(
            attrs.contains(&format!("\"schema_version\": {MATRIX_SCHEMA_VERSION},")),
            "{attrs}"
        );
        for matrix in ["bsj", "ratio", "isoform_usage"] {
            assert!(attrs.contains(&format!("\"{matrix}\": {{")), "{attrs}");
        }
        // The template tokens are the only non-JSON text in the document;
        // none may survive substitution.
        assert!(!attrs.contains('@'), "{attrs}");
        assert_eq!(attrs.matches('{').count(), attrs.matches('}').count());
        assert_eq!(attrs.matches('"').count() % 2, 0, "unbalanced quotes");
        assert_eq!(matrix_store_zattrs(), attrs);
    }

    #[test]
    fn csr_roundtrip_preserves_rows_and_explicit_zeros() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        let store = MatrixZarrStore::create(root).unwrap();
        // Explicit zero must survive: isoform_usage stores measured-zero cells.
        let rows: Vec<Vec<(u32, i32)>> = vec![vec![(0, 5), (2, 0), (7, 3)], vec![], vec![(1, 42)]];
        {
            let mut w = store.csr_matrix::<i32>("bsj").unwrap();
            for row in &rows {
                for (col, value) in row {
                    w.push_entry(*col, *value).unwrap();
                }
                w.push_indptr(w.nnz()).unwrap();
            }
            w.finish().unwrap();
        }
        let data = read_zarr_array_i32(&root.join("bsj/data")).unwrap();
        let indices = read_zarr_array_i32(&root.join("bsj/indices")).unwrap();
        let indptr = read_zarr_array_i64(&root.join("bsj/indptr")).unwrap();
        assert_eq!(data, vec![5, 0, 3, 42]);
        assert_eq!(indices, vec![0, 2, 7, 1]);
        assert_eq!(indptr, vec![0, 3, 3, 4]);
        let meta = fs::read_to_string(root.join("bsj/data/.zarray")).unwrap();
        assert!(meta.contains("\"shape\":[4]"));
        assert!(meta.contains("\"chunks\":[2000000]"));
        assert!(meta.contains("\"dtype\":\"<i4\""));
        assert!(meta.contains("\"compressor\":{\"id\":\"zstd\",\"level\":3}"));
        // One chunk file for four entries at the default chunk size.
        let chunk_files = fs::read_dir(root.join("bsj/data"))
            .unwrap()
            .filter(|e| {
                e.as_ref()
                    .unwrap()
                    .file_name()
                    .to_string_lossy()
                    .parse::<usize>()
                    .is_ok()
            })
            .count();
        assert_eq!(chunk_files, 1);
    }

    #[test]
    fn csr_flushes_chunks_at_capacity_and_handles_empty_rows() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        fs::create_dir_all(root).unwrap();
        // Row-major with an empty row and enough entries to cross several
        // chunks; chunk caps here are tiny to force multi-chunk output.
        let rows: Vec<Vec<(u32, f32)>> = vec![
            (0..5).map(|c| (c, c as f32 * 0.5)).collect(),
            vec![],
            (0..5).map(|c| (c, 1.0)).collect(),
        ];
        {
            let mut w = CsrZarrMatrixWriter::<f32>::create(root, "usage").unwrap();
            // Shrink the caps via direct field access is not possible (private
            // struct); instead push 12 entries - default cap is 2M, so assert
            // single-chunk behavior plus indptr shape here, and exercise the
            // multi-chunk path in the dedicated boundary test below.
            for row in &rows {
                for (col, value) in row {
                    w.push_entry(*col, *value).unwrap();
                }
                w.push_indptr(w.nnz()).unwrap();
            }
            w.finish().unwrap();
        }
        let data = read_zarr_array_f32(&root.join("usage/data")).unwrap();
        let indptr = read_zarr_array_i64(&root.join("usage/indptr")).unwrap();
        assert_eq!(data.len(), 10);
        assert_eq!(indptr, vec![0, 5, 5, 10]);
        // Empty row contributes no data but still advances indptr.
        assert_eq!(data[5], 1.0);
    }

    #[test]
    fn streaming_array_splits_chunks_exactly_at_capacity() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("arr");
        {
            let mut arr = StreamingZarrArray::create(tmp.path(), "arr", "<i4", "0", 4, 3).unwrap();
            // 7 elements with chunk cap 3 -> chunks 0/1 full, chunk 2 tail.
            for v in 0..7i32 {
                arr.push_slice(&v.to_le_bytes()).unwrap();
            }
            arr.finish(7).unwrap();
        }
        let mut chunk_sizes = Vec::new();
        for idx in 0..3 {
            let compressed = fs::read(dir.join(idx.to_string())).unwrap();
            chunk_sizes.push(zstd::decode_all(&compressed[..]).unwrap().len() / 4);
        }
        // Every stored chunk decodes to the full grid length; the tail is
        // zero-padded (readers clip it to the logical shape).
        assert_eq!(chunk_sizes, vec![3, 3, 3]);
        let meta = fs::read_to_string(dir.join(".zarray")).unwrap();
        assert!(meta.contains("\"shape\":[7]"));
        assert!(meta.contains("\"chunks\":[3]"));
    }

    #[test]
    fn empty_matrix_writes_metadata_only() {
        let tmp = tempfile::tempdir().unwrap();
        let store = MatrixZarrStore::create(tmp.path()).unwrap();
        store.csr_matrix::<f32>("ratio").unwrap().finish().unwrap();
        let indptr = read_zarr_array_i64(&tmp.path().join("ratio/indptr")).unwrap();
        // Zero rows still carry the leading indptr sentinel.
        assert_eq!(indptr, vec![0]);
        let meta = fs::read_to_string(tmp.path().join("ratio/indptr/.zarray")).unwrap();
        assert!(meta.contains("\"shape\":[1]"));
    }
}
