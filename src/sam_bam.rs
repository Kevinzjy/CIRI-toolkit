//! Multi-format I/O module: SAM and BAM support.
//!
//! This module provides utilities for detecting the format of genomic alignment files
//! and validating their sort order. CIRI-toolkit requires Name-sorted or Unsorted
//! inputs for correct BSJ identification.

use anyhow::{anyhow, Result};
use noodles::bam;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};

/// Supported input alignment formats.
pub enum InputFormat {
    /// Sequence Alignment Map (Text-based)
    Sam,
    /// Binary Alignment Map (BGZF-compressed)
    Bam,
}

/// One `@SQ` entry copied from the input alignment header.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HeaderReference {
    /// Reference (contig) name from the `SN:` tag.
    pub name: String,
    /// Reference length in bases from the `LN:` tag.
    pub length: usize,
}

/// Detects the alignment-file format from the leading magic bytes.
///
/// This check is intentionally lightweight because it runs before any expensive
/// validation or parser setup.
///
/// # Arguments
/// * `path` - Path to the input file.
///
/// # Returns
/// `Ok(InputFormat::Bam)` for BAM/BGZF, `Ok(InputFormat::Sam)` otherwise.
pub fn detect_format(path: &str) -> Result<InputFormat> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 4];
    // Attempt to read the first 4 bytes.
    if file.read_exact(&mut magic).is_err() {
        return Ok(InputFormat::Sam); // Small file or header-only
    }

    // BAM files start with "BAM\x01". BGZF files start with GZIP magic + extra field.
    if &magic == b"BAM\x01" || &magic == b"\x1f\x8b\x08\x04" {
        Ok(InputFormat::Bam)
    } else {
        Ok(InputFormat::Sam)
    }
}

/// Reads the input header's `@SQ` entries in file order.
///
/// `.segments.bam/.bai` must be coordinate-sorted against the same reference
/// order as the alignment file it visualizes. Borrowing the input `@SQ` order
/// keeps the synthetic header deterministic and species-agnostic (no
/// chromosome-name heuristics), and consistent with IGV sessions that load the
/// original BAM. This is a header-only read, so the cost stays O(header) even
/// for whole-genome BAM inputs.
///
/// # Arguments
/// * `path` - Path to the input SAM/BAM file.
pub fn read_header_references(path: &str) -> Result<Vec<HeaderReference>> {
    match detect_format(path)? {
        InputFormat::Bam => {
            let file = File::open(path)?;
            let mut reader = bam::io::Reader::new(file);
            let header = reader.read_header()?;
            // noodles stores reference sequences in an insertion-ordered map,
            // so this iteration order matches the BAM's physical @SQ order.
            Ok(header
                .reference_sequences()
                .iter()
                .map(|(name, reference)| HeaderReference {
                    name: String::from_utf8_lossy(name).into_owned(),
                    length: reference.length().get(),
                })
                .collect())
        }
        InputFormat::Sam => {
            let file = File::open(path)?;
            let reader = BufReader::new(file);
            let mut references = Vec::new();
            for line in reader.lines() {
                let line = line?;
                // The SAM header block ends at the first alignment record;
                // @SQ lines only exist inside that leading block.
                if !line.starts_with('@') {
                    break;
                }
                if !line.starts_with("@SQ") {
                    continue;
                }
                let mut name = None;
                let mut length = None;
                for field in line.split('\t').skip(1) {
                    if let Some(value) = field.strip_prefix("SN:") {
                        name = Some(value.to_string());
                    } else if let Some(value) = field.strip_prefix("LN:") {
                        length = value.parse::<usize>().ok();
                    }
                }
                if let (Some(name), Some(length)) = (name, length) {
                    references.push(HeaderReference { name, length });
                }
            }
            Ok(references)
        }
    }
}

/// Validates that a BAM file is not coordinate-sorted.
///
/// CIRI-toolkit's logic depends on Read 1 and Read 2 being close to each other in the file.
/// Coordinate-sorted files scatter read pairs across the genome, breaking the streaming logic.
/// The check is conservative: false negatives are preferable to silently running
/// the pipeline on a definitely unsupported ordering.
///
/// # Arguments
/// * `path` - Path to the BAM file.
pub fn check_bam_sorting(path: &str) -> Result<()> {
    let file = File::open(path)?;
    let mut reader = bam::io::Reader::new(file);
    let header = reader.read_header()?;

    use noodles::sam::header::record::value::map::header as sam_header;

    // noodles 0.66+ stores `SO` in structured `OtherFields`; formatting `Header`
    // with `Debug` does not preserve a stable textual form and silently allowed
    // coordinate-sorted BAM inputs.
    let is_coordinate = header
        .header()
        .and_then(|hd| hd.other_fields().get(&sam_header::tag::SORT_ORDER))
        // `sort_order` is noodles' byte-string value; direct equality against
        // the documented `COORDINATE` constant avoids ambiguous `AsRef`
        // inference.
        .map(|sort_order| sort_order == sam_header::sort_order::COORDINATE)
        .unwrap_or(false);
    if is_coordinate {
        return Err(anyhow!("Coordinate-sorted BAM detected. CIRI-toolkit requires Name-sorted or Unsorted BAM. Please use 'samtools sort -n' first."));
    }
    Ok(())
}

/// Validates that a plain SAM file is not coordinate-sorted.
///
/// SAM headers are deliberately inspected as text because `@HD SO` is an
/// optional, tab-delimited field on `@HD` header lines and the same
/// coordinate-ordering rule as BAM must also protect the uncompressed text
/// path. Non-`@HD` header lines (such as `@PG` command lines or `@CO`
/// comments) are ignored, and parsing stops at the first non-`@` line so
/// validation remains O(header) before alignment scanning.
///
/// # Arguments
/// * `path` - Path to the SAM file.
pub fn check_sam_sorting(path: &str) -> Result<()> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    for line in reader.lines() {
        let line = line?;
        // A SAM header block is contiguous; the first alignment line means all
        // header records have been consumed.
        if !line.starts_with('@') {
            break;
        }
        if line.starts_with("@HD\t")
            && line
                .split('\t')
                .skip(1)
                .any(|field| field == "SO:coordinate")
        {
            return Err(anyhow!("Coordinate-sorted SAM detected. CIRI-toolkit requires Name-sorted or Unsorted SAM. Please use 'samtools sort -n' first."));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    /// Returns noodles' canonical `SO:coordinate` byte value for BAM tests.
    fn coordinate_sort_order() -> &'static [u8] {
        use noodles::sam;
        sam::header::record::value::map::header::sort_order::COORDINATE
    }

    /// Builds a BAM with an explicit `@HD` sort order (or no `@HD` at all).
    ///
    /// The real BAM writer exercises the same noodles header encoding used by
    /// production inputs, avoiding assumptions about textual header formatting.
    fn bam_with_sort_order(sort_order: Option<&[u8]>) -> NamedTempFile {
        use noodles::sam;

        let file = NamedTempFile::new().unwrap();
        let mut header = sam::Header::default();
        if let Some(sort_order) = sort_order {
            use sam::header::record::value::map::header::{tag as hd_tag, Version};
            use sam::header::record::value::map::{self, Map};
            let hd = Map::<map::Header>::builder()
                .set_version(Version::new(1, 6))
                .insert(hd_tag::SORT_ORDER, sort_order)
                .build()
                .unwrap();
            header = sam::Header::builder().set_header(hd).build();
        }
        let mut writer =
            bam::io::writer::Builder.build_from_writer(File::create(file.path()).unwrap());
        writer.write_header(&header).unwrap();
        writer.try_finish().unwrap();
        file
    }

    #[test]
    fn bam_coordinate_sort_order_is_rejected() {
        let file = bam_with_sort_order(Some(coordinate_sort_order()));
        assert!(check_bam_sorting(file.path().to_str().unwrap()).is_err());
    }

    #[test]
    fn bam_non_coordinate_sort_orders_are_accepted() {
        for sort_order in ["queryname", "unsorted"] {
            let file = bam_with_sort_order(Some(sort_order.as_bytes()));
            assert!(check_bam_sorting(file.path().to_str().unwrap()).is_ok());
        }
    }

    #[test]
    fn bam_without_hd_is_accepted() {
        let file = bam_with_sort_order(None);
        assert!(check_bam_sorting(file.path().to_str().unwrap()).is_ok());
    }

    #[test]
    fn sam_coordinate_sort_order_is_rejected() {
        let mut file = NamedTempFile::new().unwrap();
        writeln!(file, "@HD\tVN:1.6\tSO:coordinate").unwrap();
        assert!(check_sam_sorting(file.path().to_str().unwrap()).is_err());
    }

    #[test]
    fn sam_non_coordinate_sort_orders_are_accepted() {
        for sort_order in ["queryname", "unsorted"] {
            let mut file = NamedTempFile::new().unwrap();
            writeln!(file, "@HD\tVN:1.6\tSO:{sort_order}").unwrap();
            assert!(check_sam_sorting(file.path().to_str().unwrap()).is_ok());
        }
    }

    #[test]
    fn sam_without_hd_is_accepted() {
        let mut file = NamedTempFile::new().unwrap();
        writeln!(file, "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*").unwrap();
        assert!(check_sam_sorting(file.path().to_str().unwrap()).is_ok());
    }

    #[test]
    fn sam_non_hd_header_lines_mentioning_so_coordinate_are_ignored() {
        // `@PG` command lines or `@CO` comments may quote `SO:coordinate`
        // (for example, a tool invocation or note) without the SAM itself being
        // coordinate-sorted; only `@HD` defines the file's sort order.
        let mut file = NamedTempFile::new().unwrap();
        write!(
            file,
            "@HD\tVN:1.6\tSO:queryname\n@PG\tID:tool\tCL:samtools sort -n # not SO:coordinate\n@CO\tSO:coordinate\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n"
        )
        .unwrap();
        assert!(check_sam_sorting(file.path().to_str().unwrap()).is_ok());
    }

    #[test]
    fn test_detect_sam() {
        let mut file = NamedTempFile::new().unwrap();
        writeln!(file, "@HD\tVN:1.6\tSO:queryname").unwrap();
        assert!(matches!(
            detect_format(file.path().to_str().unwrap()).unwrap(),
            InputFormat::Sam
        ));
    }

    #[test]
    fn test_detect_bam_bgzf() {
        let mut file = NamedTempFile::new().unwrap();
        // Standard BGZF magic bytes.
        file.write_all(&[0x1f, 0x8b, 0x08, 0x04]).unwrap();
        assert!(matches!(
            detect_format(file.path().to_str().unwrap()).unwrap(),
            InputFormat::Bam
        ));
    }

    #[test]
    fn test_detect_bam_magic() {
        let mut file = NamedTempFile::new().unwrap();
        // Standard BAM magic bytes.
        file.write_all(b"BAM\x01").unwrap();
        assert!(matches!(
            detect_format(file.path().to_str().unwrap()).unwrap(),
            InputFormat::Bam
        ));
    }

    #[test]
    fn read_header_references_parses_sam_sq_order() {
        let mut file = NamedTempFile::new().unwrap();
        writeln!(file, "@HD\tVN:1.6\tSO:queryname").unwrap();
        writeln!(file, "@SQ\tSN:1\tLN:1000").unwrap();
        writeln!(file, "@SQ\tSN:23\tLN:2000").unwrap();
        writeln!(file, "@SQ\tSN:X\tLN:3000").unwrap();
        writeln!(file, "@SQ\tSN:MT\tLN:16000").unwrap();
        writeln!(file, "r1\t0\t1\t1\t60\t4M\t*\t0\t0\tACGT\t*").unwrap();
        file.flush().unwrap();

        let references = read_header_references(file.path().to_str().unwrap()).unwrap();
        let names: Vec<&str> = references.iter().map(|r| r.name.as_str()).collect();
        assert_eq!(names, ["1", "23", "X", "MT"]);
        assert_eq!(references[0].length, 1000);
        assert_eq!(references[3].length, 16000);
    }

    #[test]
    fn read_header_references_reads_bam_sq_order() {
        use noodles::sam;
        use std::num::NonZeroUsize;

        let file = NamedTempFile::new().unwrap();
        let path = file.path().to_str().unwrap().to_string();
        // Bovine-like dictionary: numeric contigs share rank space with X/MT,
        // which is exactly the case a chromosome-name-based sort cannot handle.
        let make_reference = |length: usize| {
            sam::header::record::value::map::Map::<
                    sam::header::record::value::map::ReferenceSequence,
                >::new(NonZeroUsize::try_from(length).unwrap())
        };
        let header = sam::Header::builder()
            .add_reference_sequence("1", make_reference(1000))
            .add_reference_sequence("23", make_reference(2000))
            .add_reference_sequence("X", make_reference(3000))
            .build();
        let mut writer = bam::io::writer::Builder.build_from_writer(File::create(&path).unwrap());
        writer.write_header(&header).unwrap();
        writer.try_finish().unwrap();

        let references = read_header_references(&path).unwrap();
        let names: Vec<&str> = references.iter().map(|r| r.name.as_str()).collect();
        assert_eq!(names, ["1", "23", "X"]);
        assert_eq!(references[1].length, 2000);
    }
}
