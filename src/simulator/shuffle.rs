//! Deterministic bucketed shuffling of emitted read pairs.
//!
//! Why: the simulator streams all circular reads first and appends the linear
//! background afterwards, so a naive FASTQ carries a front-loaded BSJ cluster
//! that real libraries never have (side-thread finding on the 24G run: with
//! one BAM shard per thread, shard 0 held every circ read pair and ground for
//! ~30 minutes while the other 15 workers finished in ~1 minute). Records
//! must leave the simulator interleaved like a real library while staying
//! deterministic and memory-bounded.
//!
//! Mechanism: every emitted triplet (R1 record, R2 record, truth row) is
//! staged into one of `n_buckets` uncompressed files chosen by a shuffle RNG
//! that is separate from the content RNG, so shuffling only reorders records.
//! [`PairShuffleSink::finalize`] visits buckets in a seeded random order and
//! appends each bucket in a seeded in-memory shuffle. With the default 512
//! buckets an 80M-pair run stages ~110MB per bucket, so memory stays bounded
//! and no random-access I/O is needed. The same `--seed` reproduces identical
//! read content and identical order; the content sampling stream is untouched.

use anyhow::{bail, Result};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use indicatif::{ProgressBar, ProgressStyle};
use std::time::Duration;

use super::Lcg64;

/// One bucket's three staging files (uncompressed; flushed at finalize).
struct BucketWriters {
    r1: BufWriter<File>,
    r2: BufWriter<File>,
    truth: BufWriter<File>,
}

/// Stages emitted read triplets into buckets for deterministic shuffling.
pub(crate) struct PairShuffleSink {
    staging_dir: PathBuf,
    n_buckets: usize,
    buckets: Vec<BucketWriters>,
    pushed: usize,
}

impl PairShuffleSink {
    /// Creates the staging directory and per-bucket writers.
    ///
    /// The directory persists until [`Self::finalize`] succeeds; on a failed
    /// run it is left behind on purpose so the partial staging can be
    /// inspected, and a rerun simply overwrites the same files.
    pub(crate) fn new(staging_dir: &Path, n_buckets: usize) -> Result<Self> {
        fs::create_dir_all(staging_dir)?;
        let mut buckets = Vec::with_capacity(n_buckets);
        for k in 0..n_buckets {
            buckets.push(BucketWriters {
                r1: BufWriter::new(File::create(
                    staging_dir.join(format!("bucket_{k:04}.r1.fq")),
                )?),
                r2: BufWriter::new(File::create(
                    staging_dir.join(format!("bucket_{k:04}.r2.fq")),
                )?),
                truth: BufWriter::new(File::create(
                    staging_dir.join(format!("bucket_{k:04}.truth.tsv")),
                )?),
            });
        }
        Ok(Self {
            staging_dir: staging_dir.to_path_buf(),
            n_buckets,
            buckets,
            pushed: 0,
        })
    }

    /// Stages one read triplet into a randomly chosen bucket.
    ///
    /// `shuffle_rng` must be the dedicated shuffle stream (salted seed), never
    /// the content RNG: bucket decisions interleave with record emission and
    /// would otherwise perturb the sampled reads themselves.
    pub(crate) fn push(
        &mut self,
        r1_record: &str,
        r2_record: &str,
        truth_record: &str,
        shuffle_rng: &mut Lcg64,
    ) -> Result<()> {
        let bucket = shuffle_rng.gen_range(self.n_buckets);
        let writer = &mut self.buckets[bucket];
        writer.r1.write_all(r1_record.as_bytes())?;
        writer.r2.write_all(r2_record.as_bytes())?;
        writer.truth.write_all(truth_record.as_bytes())?;
        self.pushed += 1;
        Ok(())
    }

    /// Writes all staged triplets out in a seeded shuffled order.
    ///
    /// Buckets are visited in a random order; within a bucket the triplets
    /// (R1 chunk, R2 chunk, truth line) are Fisher-Yates shuffled in memory,
    /// so the output order is a faithful global shuffle while each bucket
    /// stays small enough to hold in RAM.
    pub(crate) fn finalize(
        mut self,
        r1_out: &mut BufWriter<File>,
        r2_out: &mut BufWriter<File>,
        truth_out: &mut BufWriter<File>,
        shuffle_rng: &mut Lcg64,
    ) -> Result<()> {
        // Drop would silently discard the per-bucket BufWriter buffers, so
        // flush every staging stream before reading any of them back.
        for bucket in &mut self.buckets {
            bucket.r1.flush()?;
            bucket.r2.flush()?;
            bucket.truth.flush()?;
        }
        let pb = ProgressBar::new(self.n_buckets as u64);
        pb.set_style(
            crate::progress::progress_style(
                // Exactly the ciri Scan1/Scan2 count-bar template
                // (pos/len + percent + avg eta + msg after the bar); the
                // shared helper registers the {avg_eta} key.
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} buckets {percent:>3}% ({avg_eta}) {msg}")?
                .progress_chars("#>-"),
        );
        // The bar unit is one shuffle bucket: finalize reads each bucket
        // back and Fisher-Yates shuffles it in memory (96-bucket cap).
        pb.enable_steady_tick(Duration::from_millis(120));
        let mut bucket: Vec<usize> = (0..self.n_buckets).collect();
        for i in (1..bucket.len()).rev() {
            bucket.swap(i, shuffle_rng.gen_range(i + 1));
        }
        for k in bucket.iter() {
            let r1_path = self.staging_dir.join(format!("bucket_{k:04}.r1.fq"));
            let r2_path = self.staging_dir.join(format!("bucket_{k:04}.r2.fq"));
            let truth_path = self.staging_dir.join(format!("bucket_{k:04}.truth.tsv"));
            let r1 = read_records(&r1_path, 4)?;
            let r2 = read_records(&r2_path, 4)?;
            let truth = read_records(&truth_path, 1)?;
            if r1.len() != r2.len() || r1.len() != truth.len() {
                bail!(
                    "shuffle bucket {k} record counts diverge: r1={} r2={} truth={}",
                    r1.len(),
                    r2.len(),
                    truth.len()
                );
            }
            let mut order: Vec<usize> = (0..r1.len()).collect();
            for i in (1..order.len()).rev() {
                order.swap(i, shuffle_rng.gen_range(i + 1));
            }
            for idx in order {
                r1_out.write_all(r1[idx].as_bytes())?;
                r2_out.write_all(r2[idx].as_bytes())?;
                truth_out.write_all(truth[idx].as_bytes())?;
            }
            for path in [&r1_path, &r2_path, &truth_path] {
                fs::remove_file(path)?;
            }
            pb.inc(1);
        }
        // Finished style drops percent/eta: the kept bar reads
        // "96/96 buckets Completed", matching the user's sample format.
        pb.set_style(
            ProgressStyle::default_bar()
                .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} buckets {msg}")?
                .progress_chars("#>-"),
        );
        // ciri main-pipeline style: keep the finished bar visible and swap
        // the message to "Completed" instead of clearing it.
        pb.finish_with_message("Completed");
        fs::remove_dir(self.staging_dir)?;
        Ok(())
    }
}

/// Reads a staging file into newline-terminated record strings.
///
/// `lines_per_record` groups FASTQ lines into 4-line records; truth staging
/// uses one line per record. A trailing group with missing lines is an
/// integrity error, not silently truncated output.
fn read_records(path: &Path, lines_per_record: usize) -> Result<Vec<String>> {
    let reader = BufReader::new(File::open(path)?);
    let mut records = Vec::new();
    let mut group = String::new();
    let mut count = 0usize;
    for line in reader.lines() {
        group.push_str(line?.as_str());
        group.push('\n');
        count += 1;
        if count == lines_per_record {
            records.push(std::mem::take(&mut group));
            count = 0;
        }
    }
    if count != 0 {
        bail!(
            "trailing partial record ({} lines) in {}",
            count,
            path.display()
        );
    }
    Ok(records)
}
