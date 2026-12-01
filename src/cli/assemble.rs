//! CLI implementation for `ciri-assemble` multi-sample isoform assembly.
//!
//! The command consumes completed second-pass sample prefixes rather than BAM
//! files. This keeps integrated assembly on the stable `.out + .segments` boundary
//! and lets users rerun usage/switching analysis without repeating expensive
//! read scanning.

use anyhow::{bail, Context, Result};
use chrono::Local;
use clap::Parser;
use rayon::ThreadPoolBuilder;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::time::Instant;

use crate::annotation::Annotation;
use crate::ciri_as::{run_ciri_assemble, CohortAssembleConfig, CohortSampleInput};
use crate::fasta::FastaReader;

/// Parsed command-line arguments for `ciri-assemble`.
#[derive(Parser, Debug)]
#[command(
    author,
    version,
    about = "Integrative assemble of circRNA isoforms from multi-sample segments",
    long_about = None
)]
struct Args {
    /// Sample list TSV.
    #[arg(short = 'i', long = "in")]
    sample_list: String,

    /// Output prefix.
    #[arg(short = 'o', long = "out")]
    out_prefix: String,

    /// Reference genome FASTA.
    #[arg(short = 'r', long = "ref")]
    ref_fasta: String,

    /// GTF annotation file.
    #[arg(short = 'a', long = "anno")]
    gtf: String,

    /// Number of parallel worker threads (0 = auto).
    #[arg(short = 't', long = "threads", default_value_t = 0)]
    threads: usize,

    /// Write bsj/ratio/usage matrices as a chunked CSR Zarr instead of TSV files
    #[arg(long)]
    zarr: bool,
}

/// Parses arguments, loads reference resources, and runs multi-sample assembly.
pub fn main() -> Result<()> {
    let run_started = Instant::now();
    let args = Args::parse();
    if args.threads > 0 {
        // ciri-assemble uses Rayon for BSJ-locus EM and later output assembly;
        // configure the global pool before any locus work. Sample ingest stays
        // serial and is not governed by this pool.
        ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()?;
    }
    let samples = read_sample_list(&args.sample_list)?;
    log_stderr(
        // Parameter header first (ciri ordering): report the reference
        // FASTA, annotation GTF and inputs before any run-status line.
        "Reference FASTA",
        &args.ref_fasta,
    );
    log_stderr("Annotation GTF", &args.gtf);
    log_stderr("Inputs", &args.sample_list);
    log_stderr(
        "Threads",
        &(if args.threads > 0 {
            args.threads.to_string()
        } else {
            format!("Auto ({})", rayon::current_num_threads())
        })
        .to_string(),
    );
    // Run status starts here. The 3+ GB human genome load is a multi-second
    // fixed cost with no internal progress surface, so stage INFO lines
    // bracket it instead of leaving a silent window at startup.
    // let fasta_started = Instant::now();
    log_stderr("Loading genome", "Building genome index...");
    let mut fasta = FastaReader::new();
    fasta.read_fasta(&args.ref_fasta)?;
    // let total_bp: u64 = fasta
    //     .chr_tcga_map
    //     .values()
    //     .map(|sequence| sequence.len() as u64)
    //     .sum();
    // log_stderr(
    //     "Genome loaded",
    //     &format!(
    //         "{} chr / {} bp",
    //         fasta.chr_tcga_map.len(),
    //         total_bp
    //     ),
    // );

    // let gtf_started = Instant::now();
    log_stderr("Loading GTF", "Building GTF index...");
    let mut annotation = Annotation::new();
    annotation.read_gtf(&args.gtf)?;

    let summary = run_ciri_assemble(CohortAssembleConfig {
        samples,
        out_prefix: &args.out_prefix,
        reference: &fasta.chr_tcga_map,
        annotation: Some(&annotation),
        zarr_output: args.zarr,
    })?;
    // ciri-assemble keeps its logs stderr-only (no `<prefix>.log` yet), but
    // the line format must stay identical to the single-sample `log_info`
    // protocol: timestamp + padded label + message.
    // --zarr swaps the three matrix TSVs for the single CSR store; the rest
    // of the output list is unchanged (user contract, 2026-12-01).
    let matrix_outputs = if args.zarr {
        format!("{}.matrix.zarr", args.out_prefix)
    } else {
        format!(
            "{}.bsj.tsv, {}.ratio.tsv, {}.isoforms.usage.tsv",
            args.out_prefix, args.out_prefix, args.out_prefix
        )
    };
    log_stderr(
        "Isoform output",
        &format!(
            "{}, {}.isoforms.gtf, {}.isoforms.all.fa, {}.isoforms.mature.fa, {}.bedpe, {}.switching.tsv",
            matrix_outputs, args.out_prefix, args.out_prefix, args.out_prefix, args.out_prefix, args.out_prefix
        ),
    );
    log_stderr(
        "Isoform summary",
        &format!(
            "Assembled {} isoforms ({:.1}% full-length) from {} circRNAs loci",
            summary.isoforms,
            if summary.isoforms > 0 {
                summary.full_length_isoforms as f64 / summary.isoforms as f64 * 100.0
            } else {
                0.0
            },
            summary.circ_rnas,
        ),
    );
    log_stderr(
        "Isoform summary",
        &format!(
            "Identified {} isoform switching events",
            summary.switching_circ_rnas
        ),
    );
    log_stderr(
        "Total runtime",
        &format!("{:.1}s", run_started.elapsed().as_secs_f64()),
    );
    Ok(())
}

/// Writes one `timestamp [INFO] label : message` line to stderr.
///
/// Mirrors `cli::ciri::log_info` so both entry points share one user-visible
/// log style; ciri-assemble stays without a `<prefix>.log` file for now.
fn log_stderr(label: &str, msg: &str) {
    let now = Local::now().format("%Y-%m-%d %H:%M:%S");
    eprintln!("{} [INFO] {:<18}: {}", now, label, msg);
}

/// Reads a headerless two-column sample manifest.
///
/// The second column is a sample prefix. `ciri-assemble` derives
/// `<prefix>.out` and `<prefix>.segments` from it so the manifest stays compact
/// and matches the second-pass output contract.
fn read_sample_list(path: &str) -> Result<Vec<CohortSampleInput>> {
    let file = File::open(path).with_context(|| format!("open sample list {path}"))?;
    let reader = BufReader::new(file);
    let mut samples = Vec::new();
    let mut seen = HashSet::new();
    for (line_idx, line_result) in reader.lines().enumerate() {
        let line = line_result?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = trimmed.split_whitespace().collect();
        if fields.len() != 2 {
            bail!(
                "{}:{} expected exactly two columns: sample_id and prefix",
                path,
                line_idx + 1
            );
        }
        if !seen.insert(fields[0].to_string()) {
            bail!(
                "{}:{} duplicate sample_id {}",
                path,
                line_idx + 1,
                fields[0]
            );
        }
        let prefix = fields[1].to_string();
        let out_path = format!("{}.out", prefix);
        let segments_path = format!("{}.segments", prefix);
        if !Path::new(&out_path).is_file() {
            bail!(
                "{}:{} missing derived .out file {}",
                path,
                line_idx + 1,
                out_path
            );
        }
        if !Path::new(&segments_path).is_file() {
            bail!(
                "{}:{} missing derived .segments file {}",
                path,
                line_idx + 1,
                segments_path
            );
        }
        samples.push(CohortSampleInput {
            sample_id: fields[0].to_string(),
            prefix,
        });
    }
    if samples.is_empty() {
        bail!("sample list {} did not contain any samples", path);
    }
    Ok(samples)
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    #[test]
    fn sample_list_requires_headerless_sample_and_prefix() {
        let dir = tempdir().unwrap();
        let prefix = dir.path().join("s1");
        std::fs::write(prefix.with_extension("out"), "circRNA_ID\n").unwrap();
        std::fs::write(prefix.with_extension("segments"), "read_id\n").unwrap();
        let list = dir.path().join("samples.tsv");
        std::fs::write(&list, format!("sampleA\t{}\n", prefix.to_string_lossy())).unwrap();

        let samples = read_sample_list(list.to_str().unwrap()).unwrap();

        assert_eq!(samples.len(), 1);
        assert_eq!(samples[0].sample_id, "sampleA");
        assert_eq!(samples[0].prefix, prefix.to_string_lossy().to_string());
    }
}
