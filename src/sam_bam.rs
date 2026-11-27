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

    // Convert header to string for robust sort-order check.
    let header_str = format!("{:?}", header);
    if header_str.contains("SO:coordinate") || header_str.contains("SortOrder(coordinate)") {
        return Err(anyhow!("Coordinate-sorted BAM detected. CIRI-toolkit requires Name-sorted or Unsorted BAM. Please use 'samtools sort -n' first."));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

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
