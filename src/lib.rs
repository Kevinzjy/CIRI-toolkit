//! CIRI-toolkit: High-performance circular RNA identification.
//!
//! This crate provides a high-performance Rust implementation of the CIRI3 algorithm
//! for identifying circular RNA back-spliced junctions (BSJ) from SAM or BAM alignment files.
//! It supports multi-threaded processing, deterministic read assignment, and
//! parity-oriented optimization against the Java reference implementation.

// Scan1/Scan2 and isoform reconstruction pass explicit contextual views through
// dense parity helpers. Parameter objects or nested generic types would obscure
// Java tie-breaking paths and add hot-path conversions without improving safety.
#![allow(clippy::too_many_arguments)]
#![allow(clippy::type_complexity)]

pub mod annotation;
pub mod circ_catalog;
pub mod ciri_as;
pub mod cli;
pub mod em;
pub mod fasta;
pub mod index_compare;
pub mod is_bsj_hg2;
pub mod matrix_zarr;
pub mod misd;
pub mod progress;
pub(crate) mod run_log;
pub mod runtime;
pub mod sam_bam;
pub mod scan1;
pub mod scan2;
pub mod simulator;
pub mod summary;
#[cfg(test)]
pub mod tests;
pub mod utils;
