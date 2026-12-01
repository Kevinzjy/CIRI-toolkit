//! Standalone simulator for CIRI-toolkit full-length reconstruction fixtures.
//!
//! The simulator is intentionally separate from the user-facing `ciri`
//! pipeline. It reads FASTA/GTF directly, samples circular isoforms and linear
//! background reads, writes paired FASTQ, emits a linear-only annotation GTF, and
//! records two truth tables: one row per circRNA and one row per read pair. The
//! output contract follows `docs/06-simulation-truth-design.md` and is designed
//! for CIRI-AS-style internal-structure/full-length isoform validation rather
//! than for reproducing the historical Perl simulator files.

mod shuffle;

use crate::fasta::FastaReader;
use anyhow::{anyhow, bail, Context, Result};
use clap::Parser;
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::env;
use std::f64::consts::TAU;
use std::fs::{create_dir_all, remove_file, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

/// Probability used by the initial simulator model to add a second isoform.
const SECOND_ISOFORM_PROBABILITY: f64 = 0.5;
/// Major isoform usage assigned to the first sample in simulated switching events.
/// Dominant-isoform usage range drawn per switching locus and sample.
///
/// Randomized (instead of the historical fixed 0.85/0.15) so EM validation and
/// switching-detection benchmarks cover diverse usage patterns and shift
/// magnitudes; draws are seeded, so fixtures stay reproducible.
const SWITCHING_DOMINANT_MIN: f64 = 0.55;
const SWITCHING_DOMINANT_MAX: f64 = 0.95;
/// Major-isoform usage range for non-switching multi-isoform loci; the major
/// identity stays the same across samples, providing the no-switch controls.
const NON_SWITCHING_MAJOR_MIN: f64 = 0.65;
const NON_SWITCHING_MAJOR_MAX: f64 = 0.95;

/// CircRNAs at or below this length use an insert distribution centered near
/// the circle length so small circles can generate full-length-supporting read
/// pairs at useful rates.
const SHORT_CIRC_FULL_LENGTH_MAX_LEN: usize = 300;

/// Fraction of short-circ fragments drawn from the full-length-enriched insert
/// distribution instead of the ordinary PE mixture.
const SHORT_CIRC_FULL_LENGTH_BIAS_FRACTION: f64 = 0.70;

/// Minimum coordinate displacement required before simulator truth calls a
/// non-BSJ circular pair `type=outward`.
///
/// The simulator does not have mapper MAPQ, alternative-hit, or soft-clip
/// evidence, so truth-side outward is intentionally a stricter pair-geometry
/// proxy: both outward-facing block boundaries must shift by at least the same
/// 19 bp anchor used by BSJ-style terminal evidence.
const OUTWARD_TRUTH_MIN_PAIR_OFFSET: usize = 19;

/// Read pairs between two stderr progress lines in the streaming read stages.
///
/// Whole-genome benchmark fixtures reach tens of millions of pairs; without
/// periodic output a multi-hour stage looks like a hung terminal.
const READ_PROGRESS_INTERVAL: usize = 1_000_000;

/// Cap on buckets for the deterministic output shuffle.
///
/// Every bucket keeps 3 staging files open until finalize, so the bucket
/// count is fd-bound (96 x 3 = 288 fds at the cap). Small fixtures use the
/// 8-bucket floor; the actual count is chosen from planned circular pairs in
/// run() so parallel test runs never exhaust the process fd limit.
const SHUFFLE_BUCKETS: usize = 96;

/// Independent RNG salt for the shuffle/bucket stream.
///
/// Deriving the shuffle stream from a salted seed keeps the content sampling
/// stream byte-identical: same seed produces the same reads, only their
/// output order is shuffled.
const SHUFFLE_RNG_SALT: u64 = 0x5EED_1F35_9E37_79B9;

/// Write-buffer bytes for FASTQ and truth TSV streaming.
///
/// 10^8-pair fixtures push ~20 GB through these writers; the default 8 KiB
/// `BufWriter` turns that into syscall-bound throughput, while 1 MiB keeps
/// memory bounded at a few MB per sample.
const STREAM_WRITE_BUFFER_BYTES: usize = 1 << 20;

/// Command-line options for the standalone simulator.
///
/// Defaults approximate a compact PE150 RNA-seq fixture. The circular and
/// linear abundance knobs are coverage means; sampled values are converted into
/// paired-end read-pair counts by the fixed formulas in the design document.
#[derive(Parser, Debug, Clone)]
#[command(
    author,
    version,
    about = "Generate CIRI simulator FASTQ and truth tables",
    long_about = None
)]
pub struct SimulateArgs {
    /// Reference genome FASTA.
    #[arg(short = 'r', long = "ref")]
    pub ref_fasta: String,

    /// Source GTF annotation used to choose circular and linear transcript exon chains.
    #[arg(short = 'a', long = "anno")]
    pub gtf: String,

    /// Output prefix; pass two prefixes to generate a matched switching pair.
    #[arg(short = 'o', long = "out", num_args = 1..)]
    pub out_prefixes: Vec<String>,

    /// Optional chromosome filter, for example `chr1`.
    #[arg(long = "chrom")]
    pub chrom: Option<String>,

    /// Number of circular RNA loci to simulate.
    #[arg(long = "circ-count", default_value_t = 100)]
    pub circ_count: usize,

    /// Number of two-isoform circRNAs whose major isoform switches between two samples.
    #[arg(long = "switching-event", default_value_t = 0)]
    pub switching_event: usize,

    /// Mean circRNA coverage; per-circ coverage is sampled with `--scale`.
    #[arg(long = "circ-coverage", default_value_t = 10.0)]
    pub circ_coverage: f64,

    /// Mean linear transcript coverage used to size the background read set.
    #[arg(long = "linear-coverage", default_value_t = 0.1)]
    pub linear_coverage: f64,

    /// Relative standard deviation for Gaussian coverage sampling.
    #[arg(long = "scale", default_value_t = 0.5)]
    pub scale: f64,

    /// Read length for ordinary paired-end reads.
    #[arg(long = "read-len", default_value_t = 150)]
    pub read_len: usize,

    /// Mean fragment span in transcript/circular coordinates.
    #[arg(long = "insert-len", default_value_t = 260)]
    pub insert_len: usize,

    /// Standard deviation of the primary fragment span distribution.
    #[arg(long = "insert-sd", default_value_t = 40.0)]
    pub insert_sd: f64,

    /// Mean fragment span for the minor long-fragment distribution.
    #[arg(long = "insert-len-minor", default_value_t = 420)]
    pub insert_len_minor: usize,

    /// Standard deviation of the minor long-fragment distribution.
    #[arg(long = "insert-sd-minor", default_value_t = 60.0)]
    pub insert_sd_minor: f64,

    /// Fraction of fragments sampled from the minor long-fragment distribution.
    #[arg(long = "minor-insert-fraction", default_value_t = 0.10)]
    pub minor_insert_fraction: f64,

    /// Per-base substitution probability for ordinary reads.
    #[arg(long = "error-rate", default_value_t = 0.002)]
    pub error_rate: f64,

    /// Per-unique-exon probability of marking an exon coordinate circRNA-exclusive.
    ///
    /// Ignored when `--ciri-long` is set; that mode derives exon truth flags
    /// from actual overlap with the linear annotation instead of randomness.
    #[arg(long = "exon-exclusive-rate", default_value_t = 0.25)]
    pub exon_exclusive_rate: f64,

    /// Optional circRNA isoform GTF that replaces annotation-based circ sampling.
    ///
    /// Each `transcript`/`exon` pair defines one circular isoform grouped under
    /// a `gene_id` circ locus. When set, `--circ-count` and
    /// `--exon-exclusive-rate` are ignored, loci are reconciled against `--anno`
    /// genes by (chrom, strand, exon-coordinate overlap) — never by identifier —
    /// and `<prefix>.annotation.gtf` is the pruned `--anno` without random
    /// exclusive-exon deletion.
    #[arg(long = "ciri-long")]
    pub ciri_long: Option<String>,

    /// Simulate circ loci that match no `--anno` gene as circ-only loci.
    ///
    /// Without this flag, unmatched loci fail the run with an explicit list so
    /// benchmark inputs cannot silently lose loci after a wrong `--anno` choice.
    #[arg(long = "allow-novel-loci", default_value_t = false)]
    pub allow_novel_loci: bool,

    /// Expand N randomly selected loci with synthetic alternative isoforms.
    ///
    /// `--ciri-long` mode only. Each selected locus gains 1..`--max-extra-isoforms`
    /// extra chains built by exon skipping from its longest input chain, with the
    /// exact per-locus count and skip positions chosen by `--seed`. Synthetic
    /// chains share the BSJ boundaries, so truth multi-isoform loci all keep one
    /// BSJ per locus — the target scenario for multi-isoform assembly benchmarks.
    #[arg(long = "multi-isoform-ratio", default_value_t = 0.0)]
    pub multi_isoform_ratio: f64,

    /// Upper bound on synthetic extra chains added per selected locus.
    #[arg(long = "max-isoforms", default_value_t = 4)]
    pub max_isoforms: usize,

    /// Lower bound of the dominant-isoform usage drawn per multi-isoform
    /// locus in single-sample mode (the dominant transcript absorbs this
    /// fraction of the locus's read pairs; remaining isoforms split the rest
    /// equally). 0 disables the usage profile and keeps the legacy
    /// round-robin/uniform isoform selection.
    #[arg(long = "major-usage-min", default_value_t = 0.0)]
    pub major_usage_min: f64,

    /// Upper bound of the dominant-isoform usage drawn per multi-isoform
    /// locus in single-sample mode. Must be >= `--major-usage-min` and <= 1.
    #[arg(long = "major-usage-max", default_value_t = 0.0)]
    pub major_usage_max: f64,

    /// Target BSJ read-pair fraction of total pairs.
    ///
    /// When set with `--total-size`, the simulator auto-computes the
    /// per-locus coverage scaling factor so the BSJ read pairs land at this
    /// fraction of total pairs. This replaces `--circ-scale`, which
    /// required manually tuning the multiplier.
    #[arg(long = "bsj-fraction")]
    pub bsj_fraction: Option<f64>,

    /// Target total sequencing output in Gbp per output sample.
    ///
    /// When > 0, the simulator converts the budget into a per-sample read
    /// pair target (`gbp * 1e9 / (2 * read_len)`), keeps the planned
    /// circular read pairs fixed, and solves the linear transcript coverage
    /// that fills the remaining budget exactly; `--linear-coverage` is
    /// ignored in this mode. The solved coverage bypasses the Gaussian
    /// noise because the total is a contract: sampling variance would
    /// silently break the requested sequencing budget. 0 disables the auto
    /// fill and restores manual `--linear-coverage` control.
    #[arg(long = "total-size")]
    pub total_size: Option<String>,

    /// Deterministic seed controlling annotation sampling, isoforms and reads.
    #[arg(long = "seed", default_value_t = 5)]
    pub seed: u64,

    /// Disable deterministic output shuffling.
    ///
    /// By default FASTQ and truth rows are shuffled (96-bucket deterministic
    /// reorder) so BSJ reads do not cluster at the file head. This flag
    /// restores the pre-shuffle streaming order (circ reads first, linear
    /// reads after) for debugging.
    #[arg(long = "no-shuffle", default_value_t = false)]
    pub no_shuffle: bool,

    /// Number of parallel generation worker threads (0 = auto)
    #[arg(short = 't', long = "threads", default_value_t = 0)]
    pub threads: usize,
}

impl SimulateArgs {
    /// Parses `--total-size` into Gbp as f64. Accepts "24G", "12", etc.
    pub fn total_size_gbp(&self) -> f64 {
        match &self.total_size {
            Some(s) => {
                let s = s.trim().to_uppercase();
                if let Some(num) = s.strip_suffix('G') {
                    num.parse::<f64>().unwrap_or(0.0)
                } else if let Some(num) = s.strip_suffix('T') {
                    num.parse::<f64>().map(|t| t * 1000.0).unwrap_or(0.0)
                } else {
                    s.parse::<f64>().unwrap_or(0.0)
                }
            }
            None => 0.0,
        }
    }
}

/// User-facing summary returned by one simulator run.
///
/// The display text is intentionally stable because development scripts use it
/// for quick fixture sanity checks. Count wording is explicit: total/circ/linear
/// values are paired-end read pairs, while the first BSJ value counts individual
/// mates crossing the circular boundary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SimulationSummary {
    /// Number of output samples.
    pub sample_count: usize,
    /// Number of simulated circRNA loci.
    pub circ_count: usize,
    /// Number of circular isoforms across all simulated circRNA loci.
    pub isoform_count: usize,
    /// Number of paired-end read pairs written to FASTQ.
    pub total_read_pairs: usize,
    /// Number of read pairs sampled from circular isoforms.
    pub circ_read_pairs: usize,
    /// Number of read pairs sampled from the filtered linear annotation.
    pub linear_read_pairs: usize,
    /// Number of individual mates crossing a circular boundary.
    pub bsj_reads: usize,
    /// Number of read pairs where at least one mate crosses a circular boundary.
    pub bsj_read_pairs: usize,
}

impl std::fmt::Display for SimulationSummary {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // The BSJ pair fraction is the acceptance metric for expression-scaled
        // benchmark fixtures: realistic BSJ contribution must stay in the
        // 1-5% band of total pairs (previous-session design decision).
        let bsj_pair_fraction_pct = if self.total_read_pairs > 0 {
            self.bsj_read_pairs as f64 / self.total_read_pairs as f64 * 100.0
        } else {
            0.0
        };
        if self.sample_count <= 1 {
            write!(
                f,
                "Simulated {} circRNAs, {} circular isoforms\nTotal {} read pairs, {} circRNA read pairs, {} linear read pairs\nBSJ feature: {} reads / {} read pairs ({:.2}% of read pairs)",
                self.circ_count,
                self.isoform_count,
                self.total_read_pairs,
                self.circ_read_pairs,
                self.linear_read_pairs,
                self.bsj_reads,
                self.bsj_read_pairs,
                bsj_pair_fraction_pct
            )
        } else {
            write!(
                f,
                "Simulated {} samples, {} circRNAs, {} circular isoforms\nTotal {} read pairs, {} circRNA read pairs, {} linear read pairs\nBSJ feature: {} reads / {} read pairs ({:.2}% of read pairs)",
                self.sample_count,
                self.circ_count,
                self.isoform_count,
                self.total_read_pairs,
                self.circ_read_pairs,
                self.linear_read_pairs,
                self.bsj_reads,
                self.bsj_read_pairs,
                bsj_pair_fraction_pct
            )
        }
    }
}

/// One deduplicated exon coordinate used as a sampling unit.
///
/// `gene_id` and `transcript_id` are deliberately excluded so shared genomic
/// exons across transcripts or genes are marked exclusive together.
#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
struct ExonKey {
    chrom: String,
    start: usize,
    end: usize,
    strand: char,
}

/// One exon interval from the source GTF.
#[derive(Clone, Debug)]
struct Exon {
    start: usize,
    end: usize,
    exclusive: bool,
}

impl Exon {
    /// Returns the 1-based closed interval length.
    fn len(&self) -> usize {
        self.end.saturating_sub(self.start).saturating_add(1)
    }
}

/// Transcript-level exon chain used by circular or linear read simulation.
#[derive(Clone, Debug)]
struct Transcript {
    chrom: String,
    gene_id: String,
    transcript_id: String,
    strand: char,
    exons: Vec<Exon>,
}

/// Parsed GTF record needed to write the filtered linear annotation.
///
/// Storing the original line lets the simulator preserve raw GTF order and
/// attributes for surviving `gene`, `transcript` and `exon` records.
#[derive(Clone, Debug)]
struct GtfRecord {
    line: String,
    feature: String,
    gene_id: Option<String>,
    transcript_id: Option<String>,
    exon_key: Option<ExonKey>,
}

/// Parsed annotation state after circRNA-exclusive exon sampling.
#[derive(Clone, Debug)]
struct AnnotationModel {
    records: Vec<GtfRecord>,
    transcripts: Vec<Transcript>,
    linear_transcripts: Vec<Transcript>,
    exclusive_exons: BTreeSet<ExonKey>,
    surviving_genes: HashSet<String>,
    surviving_transcripts: HashSet<String>,
}

/// One simulated circRNA locus.
#[derive(Clone, Debug)]
struct SimCirc {
    circ_id: String,
    chrom: String,
    start: usize,
    end: usize,
    strand: char,
    gene_id: String,
    transcript_id: String,
    isoforms: Vec<SimIsoform>,
    sampled_circ_coverage: f64,
    read_pair_count: usize,
    bsj_read_pair_count: usize,
    bsj_read_count: usize,
}

/// One transcript-derived circular isoform and its read counters.
#[derive(Clone, Debug)]
struct SimIsoform {
    isoform_id: String,
    exon_chain: Vec<Exon>,
    seq: String,
    read_pair_count: usize,
    bsj_read_pair_count: usize,
}

/// One circular locus parsed from a `--ciri-long` GTF before gene reconciliation.
///
/// `gene_id` preserves the external circ locus identity (the collapse.info
/// converter uses the CIRI-long `circ_id`). Host-gene resolution is done later
/// by exon-coordinate overlap against `--anno` because cross-source GTFs cannot
/// be joined by identifier.
#[derive(Clone, Debug)]
struct CircCatalogLocus {
    gene_id: String,
    chrom: String,
    strand: char,
    isoforms: Vec<CircCatalogIsoform>,
}

/// One circular isoform transcript from a `--ciri-long` GTF.
///
/// `exons` stays genomic ascending and non-overlapping; strand orientation is
/// applied only when the transcript-oriented sequence and source map are built,
/// matching the default sampling mode's chain representation.
#[derive(Clone, Debug)]
struct CircCatalogIsoform {
    transcript_id: String,
    exons: Vec<(usize, usize)>,
}

/// Parser accumulator type: `(gene_id, transcript_id)` -> chrom/strand/exon coords.
type CircIsoformExonMap = BTreeMap<(String, String), (String, char, Vec<(usize, usize)>)>;

/// Merged exon intervals of one annotated gene for overlap scoring.
///
/// `span_start/span_end` let the reconciliation loop skip whole genes without
/// touching their interval lists, which keeps large GTFs tractable.
#[derive(Clone, Debug)]
struct GeneIntervals {
    gene_id: String,
    intervals: Vec<(usize, usize)>,
    span_start: usize,
    span_end: usize,
}

/// Per-sample isoform usage for one circRNA.
///
/// Multi-sample fixtures keep circRNA structures fixed across samples and only
/// vary these weights. This creates a clean truth source for downstream
/// isoform-usage and major-switching validation.
#[derive(Clone, Debug)]
struct SampleCircUsage {
    weights: Vec<f64>,
}

/// Isoform usage profile for one output sample.
#[derive(Clone, Debug)]
struct SampleUsageProfile {
    prefix: String,
    by_circ: Vec<SampleCircUsage>,
}

/// Per-base source coordinate in transcript-oriented sequence space.
#[derive(Clone, Debug)]
struct SourceBase {
    coord: usize,
    exon_idx: usize,
}

/// Segment protocol fields for one mate.
#[derive(Clone, Debug)]
struct MateSegments {
    text: String,
    is_bsj: bool,
}

/// One contiguous genomic segment produced while traversing simulated source bases.
#[derive(Clone, Debug)]
struct SegmentToken {
    start: usize,
    end: usize,
    partition: usize,
}

/// Small deterministic RNG so the simulator does not add another crate-level dependency.
#[derive(Clone, Debug)]
struct Lcg64 {
    state: u64,
}

// RNG v2 contract (2026-11-29): generation randomness lives in per-locus /
// per-linear-task salted streams instead of one sequential stream, so loci
// can be simulated in parallel across threads AND across all samples at once.
// The upstream stream (annotation exclusive-exon sampling, circ sampling,
// usage profiles, budget solve) is unchanged and stays sequential. Same seed
// still reproduces byte-identical output at any thread count, but the read
// realization differs from pre-v2 binaries (fixtures generated before this
// change are not reproducible with the new mapping).
const LOCUS_STREAM_SALT: u64 = 0x5BD1_E995_5A5A_DEAD;
const LINEAR_TASK_SALT: u64 = 0xC3C3_3C3C_ABCD_EF01;
const LINEAR_COVERAGE_SALT: u64 = 0xE7E7_7E7E_9ABC_DEF0;
const TASK_PAIRS: usize = 8_000;

/// Derives the content-stream seed for one parallel generation task.
///
/// Task index mixes in via a golden-ratio multiplier and the sample index via
/// a rotation so locus/sample/task combinations land on distinct LCG states;
/// the LCG advancement decorrelates nearby seeds anyway.
fn stream_seed(seed: u64, salt: u64, task_idx: usize, sample_idx: usize) -> u64 {
    seed ^ salt
        ^ (task_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ (sample_idx as u64).rotate_left(1)
}

/// Timestamp prefix matching the ciri pipeline log format.
fn now_ts() -> String {
    chrono::Local::now().format("%Y-%m-%d %H:%M:%S").to_string()
}

/// One bare INFO phase line: `<ts> [INFO] <message>`.
fn log_info(msg: &str) {
    eprintln!("{} [INFO] {}", now_ts(), msg);
}

/// One INFO key/value line with the ciri-style 18-char label column.
fn log_kv(label: &str, value: &str) {
    eprintln!("{} [INFO] {:<17}: {}", now_ts(), label, value);
}

fn log_warn(msg: &str) {
    eprintln!("{} [WARNING] {}", now_ts(), msg);
}

/// Per-sample emit state owned across the parallel generation phases.
///
/// Writers, the salted shuffle stream, and the spill sink live here so locus
/// tasks can target every sample simultaneously; `circs` is the per-sample
/// clone that accumulates post-generation counters for the truth tables.
struct SampleEmit {
    sample_idx: usize,
    prefix: String,
    circs: Vec<SimCirc>,
    r1_tmp_path: PathBuf,
    r2_tmp_path: PathBuf,
    r1_gz_path: PathBuf,
    r2_gz_path: PathBuf,
    r1_writer: BufWriter<File>,
    r2_writer: BufWriter<File>,
    read_truth: BufWriter<File>,
    shuffle_rng: Lcg64,
    sink: shuffle::PairShuffleSink,
    next_read_index: usize,
    linear_emitted: usize,
}

impl Lcg64 {
    /// Creates a deterministic generator from the CLI seed.
    fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    /// Advances the generator and returns the next pseudo-random value.
    fn next_u64(&mut self) -> u64 {
        self.state = self
            .state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.state
    }

    /// Returns a value in `0..upper`.
    fn gen_range(&mut self, upper: usize) -> usize {
        if upper <= 1 {
            0
        } else {
            (self.next_u64() as usize) % upper
        }
    }

    /// Returns a floating point value in `[0, 1)`.
    fn gen_f64(&mut self) -> f64 {
        const SCALE: f64 = (1u64 << 53) as f64;
        ((self.next_u64() >> 11) as f64) / SCALE
    }

    /// Samples one standard normal value with Box-Muller.
    fn gen_standard_normal(&mut self) -> f64 {
        let u1 = self.gen_f64().clamp(f64::MIN_POSITIVE, 1.0 - f64::EPSILON);
        let u2 = self.gen_f64();
        (-2.0 * u1.ln()).sqrt() * (TAU * u2).cos()
    }
}

/// Creates an output path by appending a stable suffix to the user prefix.
fn prefixed_path(prefix: &str, suffix: &str) -> PathBuf {
    PathBuf::from(format!("{}{}", prefix, suffix))
}

/// Extracts a quoted GTF attribute such as `gene_id` or `transcript_id`.
fn attr_value(attrs: &str, key: &str) -> Option<String> {
    for item in attrs.split(';') {
        let trimmed = item.trim();
        if !trimmed.starts_with(key) {
            continue;
        }
        return trimmed.split('"').nth(1).map(str::to_string);
    }
    None
}

/// Parses the GTF, samples circRNA-exclusive unique exon coordinates, and builds models.
///
/// The exclusive sampling unit is `(chrom, start, end, strand)`. All records
/// sharing that coordinate are removed from the filtered linear annotation and
/// from linear read simulation, while circular simulation continues to use the
/// complete source transcript set.
fn read_annotation_model(
    gtf: &str,
    chrom_filter: Option<&str>,
    exon_exclusive_rate: f64,
    rng: &mut Lcg64,
) -> Result<AnnotationModel> {
    let file = File::open(gtf).with_context(|| format!("cannot open GTF: {gtf}"))?;
    let reader = BufReader::new(file);
    let mut records = Vec::new();
    let mut transcript_exons: BTreeMap<(String, String, String), (char, Vec<(ExonKey, Exon)>)> =
        BTreeMap::new();
    let mut unique_exons = BTreeSet::new();

    for line_res in reader.lines() {
        let line = line_res?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            continue;
        }
        if let Some(chrom) = chrom_filter {
            if fields[0] != chrom {
                continue;
            }
        }
        let feature = fields[2].to_string();
        if !matches!(feature.as_str(), "gene" | "transcript" | "exon") {
            continue;
        }
        let chrom = fields[0].to_string();
        let start = fields[3].parse::<usize>()?;
        let end = fields[4].parse::<usize>()?;
        let strand = fields[6].chars().next().unwrap_or('+');
        let gene_id = attr_value(fields[8], "gene_id");
        let transcript_id = attr_value(fields[8], "transcript_id");
        let exon_key = (feature == "exon").then(|| ExonKey {
            chrom: chrom.clone(),
            start,
            end,
            strand,
        });

        if let Some(key) = &exon_key {
            unique_exons.insert(key.clone());
            let gene = gene_id.clone().unwrap_or_else(|| "NA".to_string());
            let tx = transcript_id
                .clone()
                .unwrap_or_else(|| format!("{gene}:tx"));
            transcript_exons
                .entry((chrom.clone(), gene, tx))
                .or_insert_with(|| (strand, Vec::new()))
                .1
                .push((
                    key.clone(),
                    Exon {
                        start,
                        end,
                        exclusive: false,
                    },
                ));
        }

        records.push(GtfRecord {
            line,
            feature,
            gene_id,
            transcript_id,
            exon_key,
        });
    }

    let mut exclusive_exons = BTreeSet::new();
    // Rate 0 is used by `--ciri-long` mode; skipping the draw loop keeps that
    // mode free of pointless RNG consumption and avoids the pathological
    // gen_f64()==0.0 case marking an exon exclusive.
    if exon_exclusive_rate > 0.0 {
        for exon in &unique_exons {
            if rng.gen_f64() <= exon_exclusive_rate {
                exclusive_exons.insert(exon.clone());
            }
        }
    }

    let mut transcripts = Vec::new();
    let mut linear_transcripts = Vec::new();
    let mut surviving_genes = HashSet::new();
    let mut surviving_transcripts = HashSet::new();

    for ((chrom, gene_id, transcript_id), (strand, exon_items)) in transcript_exons {
        let mut full_exons = Vec::new();
        let mut linear_exons = Vec::new();
        for (key, mut exon) in exon_items {
            exon.exclusive = exclusive_exons.contains(&key);
            full_exons.push(exon.clone());
            if !exon.exclusive {
                linear_exons.push(exon);
            }
        }
        full_exons.sort_by_key(|exon| exon.start);
        linear_exons.sort_by_key(|exon| exon.start);
        if !full_exons.is_empty() {
            transcripts.push(Transcript {
                chrom: chrom.clone(),
                gene_id: gene_id.clone(),
                transcript_id: transcript_id.clone(),
                strand,
                exons: full_exons,
            });
        }
        if !linear_exons.is_empty() {
            surviving_genes.insert(gene_id.clone());
            surviving_transcripts.insert(transcript_id.clone());
            linear_transcripts.push(Transcript {
                chrom,
                gene_id,
                transcript_id,
                strand,
                exons: linear_exons,
            });
        }
    }

    Ok(AnnotationModel {
        records,
        transcripts,
        linear_transcripts,
        exclusive_exons,
        surviving_genes,
        surviving_transcripts,
    })
}

/// Writes the linear annotation GTF after removing circRNA-exclusive exon coordinates.
///
/// Only `gene`, `transcript` and `exon` records are emitted, and the surviving
/// records are written in the same order as the raw input GTF so annotation
/// diffs are deterministic and easy to inspect.
fn write_linear_annotation(model: &AnnotationModel, prefix: &str) -> Result<()> {
    let mut writer = BufWriter::new(File::create(prefixed_path(prefix, ".annotation.gtf"))?);
    for record in &model.records {
        match record.feature.as_str() {
            "gene" => {
                let Some(gene_id) = &record.gene_id else {
                    continue;
                };
                if model.surviving_genes.contains(gene_id) {
                    writeln!(writer, "{}", record.line)?;
                }
            }
            "transcript" => {
                let Some(transcript_id) = &record.transcript_id else {
                    continue;
                };
                if model.surviving_transcripts.contains(transcript_id) {
                    writeln!(writer, "{}", record.line)?;
                }
            }
            "exon" => {
                let Some(exon_key) = &record.exon_key else {
                    continue;
                };
                let Some(transcript_id) = &record.transcript_id else {
                    continue;
                };
                if !model.exclusive_exons.contains(exon_key)
                    && model.surviving_transcripts.contains(transcript_id)
                {
                    writeln!(writer, "{}", record.line)?;
                }
            }
            _ => {}
        }
    }
    Ok(())
}

/// Parses a circRNA isoform GTF into loci and enforces the simulation contract.
///
/// The GTF contract mirrors `<prefix>.isoforms.gtf`: `exon` rows define each
/// circular isoform under a `gene_id` locus group with a unique
/// `transcript_id`; `transcript` rows are optional, but when present their
/// `start/end` must equal the exon-chain extremes (the BSJ boundaries).
/// Validation is deliberately strict because simulator truth inherits every
/// coordinate from this file: exons must sit inside the reference, chains must
/// merge into non-overlapping genomic ascending intervals, and one locus must
/// keep a single chrom/strand. Isoforms shorter than `--read-len` are dropped
/// deterministically (with a run summary) instead of failing the whole run.
///
/// Returns the surviving loci plus the per-locus `bsj_reads` expression map
/// keyed by `gene_id`. The map is the CIRI-long expression evidence used for
/// per-locus depth weighting; loci missing from it fall back to uniform
/// `--circ-coverage` in `build_circs_from_annotation`.
fn read_circ_catalog_model(
    circ_gtf: &str,
    reference: &HashMap<String, String>,
    chrom_filter: Option<&str>,
    read_len: usize,
) -> Result<(Vec<CircCatalogLocus>, HashMap<String, u64>)> {
    let file = File::open(circ_gtf).with_context(|| format!("cannot open circ GTF: {circ_gtf}"))?;
    let reader = BufReader::new(file);
    // (gene_id, transcript_id) -> (chrom, strand, raw exon coords)
    let mut isoform_exons: CircIsoformExonMap = BTreeMap::new();
    // transcript_id -> (gene_id, start, end); optional extremes validation only.
    let mut transcript_rows: BTreeMap<String, (String, usize, usize)> = BTreeMap::new();
    // Locus first-appearance order keeps output reproducible against the input file.
    let mut locus_order: Vec<String> = Vec::new();
    let mut locus_index: HashMap<String, usize> = HashMap::new();
    let mut locus_bsj_reads_map: HashMap<String, u64> = HashMap::new();

    for line_result in reader.lines() {
        let line = line_result?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            continue;
        }
        if let Some(chrom) = chrom_filter {
            if fields[0] != chrom {
                continue;
            }
        }
        let feature = fields[2];
        if feature != "exon" && feature != "transcript" {
            continue;
        }
        let chrom = fields[0].to_string();
        let start: usize = fields[3]
            .parse()
            .with_context(|| format!("parse circ GTF start coordinate: {line}"))?;
        let end: usize = fields[4]
            .parse()
            .with_context(|| format!("parse circ GTF end coordinate: {line}"))?;
        let strand = fields[6].chars().next().unwrap_or('+');
        let gene_id = attr_value(fields[8], "gene_id")
            .ok_or_else(|| anyhow!("circ GTF line missing gene_id: {line}"))?;
        let transcript_id = attr_value(fields[8], "transcript_id")
            .ok_or_else(|| anyhow!("circ GTF line missing transcript_id: {line}"))?;
        // Extract BSJ read count from --ciri-long GTF attributes (score column
        // or explicit bsj_reads attribute) for expression-weighted coverage.
        let bsj_reads = attr_value(fields[8], "bsj_reads")
            .and_then(|v| v.parse::<u64>().ok())
            .or_else(|| fields[5].parse::<u64>().ok())
            .unwrap_or(0);
        if feature == "transcript" {
            transcript_rows.insert(transcript_id, (gene_id, start, end));
            continue;
        }
        if !locus_index.contains_key(&gene_id) {
            locus_index.insert(gene_id.clone(), locus_order.len());
            locus_order.push(gene_id.clone());
            locus_bsj_reads_map.insert(gene_id.clone(), bsj_reads);
        }
        let entry = isoform_exons
            .entry((gene_id.clone(), transcript_id.clone()))
            .or_insert_with(|| (chrom.clone(), strand, Vec::new()));
        if entry.0 != chrom || entry.1 != strand {
            bail!(
                "circ GTF isoform {transcript_id} mixes chrom/strand: {}:{} vs {}:{}",
                entry.0,
                entry.1,
                chrom,
                strand
            );
        }
        entry.2.push((start, end));
    }

    let mut loci: Vec<Option<CircCatalogLocus>> = locus_order
        .iter()
        .map(|gene_id| {
            Some(CircCatalogLocus {
                gene_id: gene_id.clone(),
                chrom: String::new(),
                strand: '+',
                isoforms: Vec::new(),
            })
        })
        .collect();
    let mut seen_transcripts: HashSet<String> = HashSet::new();
    let mut skipped_short_isoforms = 0usize;
    let mut dropped_loci = 0usize;
    for ((gene_id, transcript_id), (chrom, strand, mut exons)) in isoform_exons {
        if !seen_transcripts.insert(transcript_id.clone()) {
            bail!("duplicate transcript_id in circ GTF: {transcript_id}");
        }
        let locus_idx = locus_index[&gene_id];
        let locus = loci[locus_idx].as_mut().expect("registered locus");
        if locus.chrom.is_empty() {
            locus.chrom = chrom.clone();
            locus.strand = strand;
        } else if locus.chrom != chrom || locus.strand != strand {
            bail!(
                "circ GTF locus {gene_id} mixes chrom/strand: {}:{} vs {}:{}",
                locus.chrom,
                locus.strand,
                chrom,
                strand
            );
        }
        exons.sort_unstable_by_key(|&(start, end)| (start, end));
        for window in exons.windows(2) {
            if window[1].0 <= window[0].1 {
                bail!(
                    "circ GTF isoform {transcript_id} has overlapping exons: {}:{}-{} vs {}-{}",
                    chrom,
                    window[0].0,
                    window[0].1,
                    window[1].0,
                    window[1].1
                );
            }
        }
        let chr_len = reference.get(&chrom).ok_or_else(|| {
            anyhow!(
                "circ GTF isoform {transcript_id} references chromosome {chrom} missing from the reference FASTA"
            )
        })?.len();
        for &(exon_start, exon_end) in &exons {
            if exon_start == 0 || exon_end > chr_len {
                bail!(
                    "circ GTF isoform {transcript_id} has exon {chrom}:{exon_start}-{exon_end} outside reference bounds 1-{chr_len}"
                );
            }
        }
        // Transcript rows are optional, but when the writer emitted one its
        // span must equal the chain extremes so BSJ truth stays unambiguous.
        if let Some((row_gene, row_start, row_end)) = transcript_rows.get(&transcript_id) {
            let chain_start = exons.first().expect("nonempty after overlap check").0;
            let chain_end = exons.last().expect("nonempty after overlap check").1;
            if *row_gene != gene_id || *row_start != chain_start || *row_end != chain_end {
                bail!(
                    "circ GTF transcript row {transcript_id} span {row_start}-{row_end} does not match exon-chain extremes {chain_start}-{chain_end}"
                );
            }
        }
        let isoform_len: usize = exons.iter().map(|(start, end)| end - start + 1).sum();
        if isoform_len < read_len {
            skipped_short_isoforms += 1;
            continue;
        }
        locus.isoforms.push(CircCatalogIsoform {
            transcript_id,
            exons,
        });
    }
    let mut built = Vec::with_capacity(loci.len());
    for locus in loci.into_iter().flatten() {
        if locus.isoforms.is_empty() {
            dropped_loci += 1;
            continue;
        }
        built.push(locus);
    }
    if skipped_short_isoforms > 0 || dropped_loci > 0 {
        // Dropped loci/isoforms silently reduce the catalog; surface this as
        // a warning so users notice catalog losses instead of a bare stat.
        log_warn(&format!(
            "Loaded {} circ loci from {circ_gtf} ({} isoforms shorter than --read-len dropped, {} loci dropped)",
            built.len(),
            skipped_short_isoforms,
            dropped_loci
        ));
    }
    Ok((built, locus_bsj_reads_map))
}

/// Returns reverse-complemented DNA, mapping non-ACGT bases to `N`.
fn revcomp(seq: &str) -> String {
    seq.as_bytes()
        .iter()
        .rev()
        .map(|base| match base.to_ascii_uppercase() {
            b'A' => 'T',
            b'T' => 'A',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'N',
        })
        .collect()
}

/// Slices one 1-based closed genomic exon interval from the reference.
fn genomic_slice<'a>(
    reference: &'a HashMap<String, String>,
    chrom: &str,
    exon: &Exon,
) -> Result<&'a str> {
    let chr_seq = reference
        .get(chrom)
        .with_context(|| format!("reference FASTA does not contain chromosome {chrom}"))?;
    if exon.start == 0 || exon.end > chr_seq.len() || exon.start > exon.end {
        bail!("invalid exon interval {chrom}:{}-{}", exon.start, exon.end);
    }
    Ok(&chr_seq[exon.start - 1..exon.end])
}

/// Builds transcript-oriented sequence for a selected exon chain.
///
/// Negative-strand transcripts are emitted in reverse genomic exon order with
/// each exon reverse-complemented, so sampled offsets follow transcript/read
/// orientation while truth coordinates remain 1-based closed genomic intervals.
fn isoform_sequence(
    reference: &HashMap<String, String>,
    chrom: &str,
    strand: char,
    exons: &[Exon],
) -> Result<String> {
    let mut seq = String::new();
    if strand == '-' {
        for exon in exons.iter().rev() {
            seq.push_str(&revcomp(genomic_slice(reference, chrom, exon)?));
        }
    } else {
        for exon in exons {
            seq.push_str(genomic_slice(reference, chrom, exon)?);
        }
    }
    Ok(seq)
}

/// Builds a per-base coordinate map in transcript-oriented sequence order.
///
/// The map lets read truth convert simulated offsets back into compact genomic
/// segment tokens without guessing across exon boundaries.
fn source_map_for_exons(exons: &[Exon], strand: char) -> Vec<SourceBase> {
    let mut map = Vec::new();
    if strand == '-' {
        for (exon_idx, exon) in exons.iter().enumerate().rev() {
            for coord in (exon.start..=exon.end).rev() {
                map.push(SourceBase { coord, exon_idx });
            }
        }
    } else {
        for (exon_idx, exon) in exons.iter().enumerate() {
            for coord in exon.start..=exon.end {
                map.push(SourceBase { coord, exon_idx });
            }
        }
    }
    map
}

/// Formats exon coordinates in the compact `start-end:strand` protocol.
fn exon_chain_string(exons: &[Exon], strand: char) -> String {
    exons
        .iter()
        .map(|exon| {
            let suffix = if exon.exclusive { "*" } else { "" };
            format!("{}-{}:{}{}", exon.start, exon.end, strand, suffix)
        })
        .collect::<Vec<_>>()
        .join(",")
}

/// Takes a sequence slice in circular coordinate space.
fn circular_slice(seq: &str, start: usize, len: usize) -> String {
    let bytes = seq.as_bytes();
    let mut out = String::with_capacity(len);
    for offset in 0..len {
        out.push(bytes[(start + offset) % bytes.len()] as char);
    }
    out
}

/// Takes a linear slice if it fits entirely within the sequence.
fn linear_slice(seq: &str, start: usize, len: usize) -> Option<&str> {
    seq.get(start..start + len)
}

/// Returns whether an interval crosses the circular boundary in template space.
fn crosses_boundary(start: usize, len: usize, seq_len: usize) -> bool {
    start + len > seq_len
}

/// Formats mate segments for one simulated read.
///
/// The simulator truth emits segments in read-chain order.
///
/// This preserves circRNA topology. A plus-strand BSJ read is represented as
/// the circ-end-side source blocks followed by `<bsj>` and then the
/// circ-start-side blocks; negative-strand isoforms use the transcript-oriented
/// source map, so walking forward through `source_map` gives the comparable
/// read-chain order after reverse-complement normalization.
fn format_segments(
    source_map: &[SourceBase],
    strand: char,
    start: usize,
    len: usize,
    circular: bool,
) -> MateSegments {
    let seq_len = source_map.len();
    let positions: Vec<usize> = (0..len)
        .map(|offset| {
            if circular {
                (start + offset) % seq_len
            } else {
                start + offset
            }
        })
        .collect();
    let mut segments = Vec::new();
    let mut current: Option<(usize, usize, usize, usize)> = None;
    let mut is_bsj = false;
    let mut partition = 0usize;
    let flush_current =
        |segments: &mut Vec<SegmentToken>, current: &mut Option<(usize, usize, usize, usize)>| {
            if let Some((min_coord, max_coord, _exon_idx, partition)) = current.take() {
                segments.push(SegmentToken {
                    start: min_coord,
                    end: max_coord,
                    partition,
                });
            }
        };

    for (idx, pos) in positions.iter().copied().enumerate() {
        if idx > 0 && circular {
            let prev = positions[idx - 1];
            if (prev == seq_len - 1 && pos == 0) || (prev == 0 && pos == seq_len - 1) {
                flush_current(&mut segments, &mut current);
                partition += 1;
                is_bsj = true;
            }
        }

        let base = &source_map[pos];
        match current {
            Some((ref mut min_coord, ref mut max_coord, exon_idx, existing_partition))
                if exon_idx == base.exon_idx
                    && existing_partition == partition
                    && (base.coord.abs_diff(*min_coord) == 1
                        || base.coord.abs_diff(*max_coord) == 1) =>
            {
                *min_coord = (*min_coord).min(base.coord);
                *max_coord = (*max_coord).max(base.coord);
            }
            Some(_) => {
                flush_current(&mut segments, &mut current);
                current = Some((base.coord, base.coord, base.exon_idx, partition));
            }
            None => current = Some((base.coord, base.coord, base.exon_idx, partition)),
        }
    }
    flush_current(&mut segments, &mut current);

    let mut out = Vec::with_capacity(segments.len() + usize::from(is_bsj));
    let mut previous_partition = None;
    for segment in segments {
        if previous_partition.is_some_and(|partition| partition != segment.partition) {
            out.push("<bsj>".to_string());
        }
        out.push(format!("{}-{}:{strand}", segment.start, segment.end));
        previous_partition = Some(segment.partition);
    }
    let text = out.join("|");

    MateSegments { text, is_bsj }
}

/// Returns the genomic span of the first read-chain block for one mate.
///
/// This mirrors the first mapper-visible block used by the simulator's
/// pair-orientation truth rule. The first block is enough here because
/// `type=outward` is a pair-level orientation class; downstream exon-junction
/// support is still carried by the full segment chain.
fn first_read_chain_segment_span(
    source_map: &[SourceBase],
    start: usize,
    len: usize,
    circular: bool,
) -> Option<(usize, usize)> {
    let seq_len = source_map.len();
    let mut iter = (0..len).map(|offset| {
        if circular {
            (start + offset) % seq_len
        } else {
            start + offset
        }
    });
    let first_pos = iter.next()?;
    let first = &source_map[first_pos];
    let mut min_coord = first.coord;
    let mut max_coord = first.coord;
    let exon_idx = first.exon_idx;
    let mut prev_pos = first_pos;

    for pos in iter {
        if circular
            && ((prev_pos == seq_len - 1 && pos == 0) || (prev_pos == 0 && pos == seq_len - 1))
        {
            break;
        }
        let base = &source_map[pos];
        if base.exon_idx != exon_idx
            || (base.coord.abs_diff(min_coord) != 1 && base.coord.abs_diff(max_coord) != 1)
        {
            break;
        }
        min_coord = min_coord.min(base.coord);
        max_coord = max_coord.max(base.coord);
        prev_pos = pos;
    }

    Some((min_coord, max_coord))
}

/// Tests the simulator-side outward-facing pair truth geometry.
///
/// R1 maps in the transcript strand direction, while R2 maps in the opposite
/// direction because its emitted sequence is reverse-complemented. A simulator
/// `type=outward` pair requires the reverse-oriented block to sit left of the
/// forward-oriented block with a clear 19 bp displacement at both block
/// boundaries. Overlap is not required because the truth label describes
/// observable pair orientation, not a RO-overlap subtype; however tiny shifts
/// are left as `forward` so evaluation does not reward ambiguous outward calls.
fn is_outward_facing_truth(
    source_map: &[SourceBase],
    strand: char,
    r1_start: usize,
    r2_start: usize,
    read_len: usize,
) -> bool {
    let Some(r1_span) = first_read_chain_segment_span(source_map, r1_start, read_len, true) else {
        return false;
    };
    let Some(r2_span) = first_read_chain_segment_span(source_map, r2_start, read_len, true) else {
        return false;
    };
    let (reverse_span, forward_span) = if strand == '-' {
        (r1_span, r2_span)
    } else {
        (r2_span, r1_span)
    };
    let start_offset = forward_span.0.saturating_sub(reverse_span.0);
    let end_offset = forward_span.1.saturating_sub(reverse_span.1);
    start_offset >= OUTWARD_TRUTH_MIN_PAIR_OFFSET && end_offset >= OUTWARD_TRUTH_MIN_PAIR_OFFSET
}

/// Samples a non-negative coverage value from the configured Gaussian model.
fn sample_coverage(mean: f64, scale: f64, rng: &mut Lcg64) -> f64 {
    if mean <= 0.0 {
        return 0.0;
    }
    if scale <= 0.0 {
        return mean;
    }
    (mean + rng.gen_standard_normal() * mean * scale).max(0.0)
}

/// Resolves the number of circular read pairs for one circRNA.
///
/// The `max(1, ...)` rule makes `--circ-count` mean "circRNAs with at least one
/// circular read pair" and is part of the simulator truth contract.
fn circular_pair_count(circ_len: usize, coverage: f64, read_len: usize) -> usize {
    ((circ_len as f64 * coverage) / (read_len as f64 * 2.0))
        .round()
        .max(1.0) as usize
}

/// Resolves the linear background size from sampled transcript coverage.
fn linear_pair_target(
    transcripts: &[Transcript],
    args: &SimulateArgs,
    sampled_linear_coverage: f64,
) -> usize {
    let total_bases: usize = transcripts
        .iter()
        .flat_map(|tx| tx.exons.iter())
        .map(Exon::len)
        .sum();
    ((total_bases as f64 * sampled_linear_coverage) / (args.read_len as f64 * 2.0))
        .round()
        .max(0.0) as usize
}

/// Samples a PE-style fragment span from a primary/minor normal mixture.
///
/// The result is clamped to at least the read length because paired-end geometry
/// in this simulator represents an outer fragment span.
fn sample_insert_len(args: &SimulateArgs, rng: &mut Lcg64) -> usize {
    let use_minor = rng.gen_f64() < args.minor_insert_fraction;
    let (mean, sd) = if use_minor {
        (args.insert_len_minor as f64, args.insert_sd_minor)
    } else {
        (args.insert_len as f64, args.insert_sd)
    };
    let sampled = mean + rng.gen_standard_normal() * sd;
    sampled.round().max(args.read_len as f64) as usize
}

/// Samples a fragment span for one circular molecule.
fn sample_circular_insert_len(seq_len: usize, args: &SimulateArgs, rng: &mut Lcg64) -> usize {
    if seq_len > SHORT_CIRC_FULL_LENGTH_MAX_LEN
        || rng.gen_f64() >= SHORT_CIRC_FULL_LENGTH_BIAS_FRACTION
    {
        return sample_insert_len(args, rng);
    }

    let mean = seq_len as f64;
    let sd = ((seq_len as f64) * 0.06).max(8.0);
    let lower = args.read_len as f64;
    let upper = (seq_len + args.read_len / 3).max(args.read_len) as f64;
    let sampled = mean + rng.gen_standard_normal() * sd;
    sampled.round().clamp(lower, upper) as usize
}

/// Applies simple substitution errors to sampled reads.
fn mutate_read(seq: &str, error_rate: f64, rng: &mut Lcg64) -> String {
    if error_rate <= 0.0 {
        return seq.to_string();
    }
    let mut out = String::with_capacity(seq.len());
    for base in seq.bytes() {
        let upper = base.to_ascii_uppercase();
        if !matches!(upper, b'A' | b'C' | b'G' | b'T') || rng.gen_f64() >= error_rate {
            out.push(upper as char);
            continue;
        }
        let choices = match upper {
            b'A' => [b'C', b'G', b'T'],
            b'C' => [b'A', b'G', b'T'],
            b'G' => [b'A', b'C', b'T'],
            b'T' => [b'A', b'C', b'G'],
            _ => unreachable!(),
        };
        out.push(choices[rng.gen_range(choices.len())] as char);
    }
    out
}

/// Writes one FASTQ record with stable metadata in the header.
/// Builds one 4-line FASTQ record as a single string.
///
/// Split out of `write_fastq` so the shuffled sink can stage records as
/// self-contained units; the output format is byte-identical.
fn fastq_record(read_id: &str, seq: &str, qual: &str, metadata: &str) -> String {
    format!("@{read_id} {metadata}\n{seq}\n+\n{qual}\n")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FastqCompressor {
    Pigz,
    Gzip,
}

impl FastqCompressor {
    /// Returns the external program name used for compression.
    fn program(self) -> &'static str {
        match self {
            Self::Pigz => "pigz",
            Self::Gzip => "gzip",
        }
    }
}

/// Selects the external FASTQ compressor before simulation work starts.
fn select_fastq_compressor() -> Result<FastqCompressor> {
    let compressor = select_fastq_compressor_from_availability(
        executable_exists("pigz"),
        executable_exists("gzip"),
    )?;
    if compressor == FastqCompressor::Gzip {
        log_warn("pigz not found; falling back to gzip for simulator FASTQ compression");
    }
    Ok(compressor)
}

/// Returns whether an executable can be found in `PATH`.
fn executable_exists(program: &str) -> bool {
    if program.is_empty() {
        return false;
    }
    let Some(paths) = env::var_os("PATH") else {
        return false;
    };
    env::split_paths(&paths).any(|dir| is_executable_file(&dir.join(program)))
}

#[cfg(unix)]
fn is_executable_file(path: &Path) -> bool {
    use std::os::unix::fs::PermissionsExt;

    path.is_file()
        && path
            .metadata()
            .map(|metadata| metadata.permissions().mode() & 0o111 != 0)
            .unwrap_or(false)
}

#[cfg(not(unix))]
fn is_executable_file(path: &Path) -> bool {
    path.is_file()
}

fn select_fastq_compressor_from_availability(
    has_pigz: bool,
    has_gzip: bool,
) -> Result<FastqCompressor> {
    if has_pigz {
        Ok(FastqCompressor::Pigz)
    } else if has_gzip {
        Ok(FastqCompressor::Gzip)
    } else {
        bail!("failed to compress simulator FASTQ: neither pigz nor gzip was found in PATH")
    }
}

/// Compresses one completed simulator FASTQ with the selected compressor.
fn compress_fastq_to_gz(
    input_path: &Path,
    output_path: &Path,
    compressor: FastqCompressor,
) -> Result<()> {
    run_fastq_compressor(compressor.program(), input_path, output_path)?;
    remove_file(input_path)
        .with_context(|| format!("remove temporary FASTQ {}", input_path.display()))?;
    Ok(())
}

/// Runs one external FASTQ compressor and fails if it cannot produce output.
fn run_fastq_compressor(program: &str, input_path: &Path, output_path: &Path) -> Result<()> {
    let output = File::create(output_path)
        .with_context(|| format!("create compressed FASTQ {}", output_path.display()))?;
    let status = match Command::new(program)
        .arg("-n")
        .arg("-c")
        .arg(input_path)
        .stdout(Stdio::from(output))
        .stderr(Stdio::null())
        .status()
    {
        Ok(status) => status,
        Err(err) if err.kind() == std::io::ErrorKind::NotFound => {
            let _ = remove_file(output_path);
            bail!("{program} disappeared before FASTQ compression could run");
        }
        Err(err) => {
            let _ = remove_file(output_path);
            return Err(err).with_context(|| format!("run {program}"));
        }
    };

    if status.success() {
        Ok(())
    } else {
        let _ = remove_file(output_path);
        bail!(
            "{program} exited with {status} while compressing {}",
            input_path.display()
        )
    }
}

/// Selects circular exon windows from full source transcripts.
fn build_circs(
    transcripts: &[Transcript],
    reference: &HashMap<String, String>,
    args: &SimulateArgs,
    rng: &mut Lcg64,
) -> Result<Vec<SimCirc>> {
    let min_len = args.read_len.max(80);
    let mut candidates: Vec<usize> = transcripts
        .iter()
        .enumerate()
        .filter_map(|(idx, tx)| (tx.exons.len() >= 2).then_some(idx))
        .collect();
    for i in (1..candidates.len()).rev() {
        let j = rng.gen_range(i + 1);
        candidates.swap(i, j);
    }

    let mut circs = Vec::new();
    let mut switching_candidate_count = 0usize;
    for tx_idx in candidates {
        if circs.len() >= args.circ_count {
            break;
        }
        let tx = &transcripts[tx_idx];
        let max_window = tx.exons.len().min(8);
        let min_window = 2;
        if max_window < min_window {
            continue;
        }
        let window_len = min_window + rng.gen_range(max_window - min_window + 1);
        let window_start = rng.gen_range(tx.exons.len() - window_len + 1);
        let mut exon_window = tx.exons[window_start..window_start + window_len].to_vec();
        exon_window.sort_by_key(|exon| exon.start);

        let seq = isoform_sequence(reference, &tx.chrom, tx.strand, &exon_window)?;
        if seq.len() < min_len {
            continue;
        }
        let sampled_circ_coverage = sample_coverage(args.circ_coverage, args.scale, rng);
        let read_pair_count = circular_pair_count(seq.len(), sampled_circ_coverage, args.read_len);
        let start = exon_window.iter().map(|exon| exon.start).min().unwrap();
        let end = exon_window.iter().map(|exon| exon.end).max().unwrap();
        let circ_id = format!("{}:{}|{}", tx.chrom, start, end);
        let mut isoforms = vec![SimIsoform {
            isoform_id: "isoform1".to_string(),
            exon_chain: exon_window.clone(),
            seq,
            read_pair_count: 0,
            bsj_read_pair_count: 0,
        }];

        let force_switching_candidate =
            args.out_prefixes.len() > 1 && switching_candidate_count < args.switching_event;
        if exon_window.len() >= 3
            && read_pair_count >= 2
            && (force_switching_candidate || rng.gen_f64() < SECOND_ISOFORM_PROBABILITY)
        {
            let skip_idx = 1 + rng.gen_range(exon_window.len() - 2);
            let skipped: Vec<Exon> = exon_window
                .iter()
                .enumerate()
                .filter_map(|(idx, exon)| (idx != skip_idx).then_some(exon.clone()))
                .collect();
            let skipped_seq = isoform_sequence(reference, &tx.chrom, tx.strand, &skipped)?;
            if skipped_seq.len() >= min_len {
                isoforms.push(SimIsoform {
                    isoform_id: "isoform2".to_string(),
                    exon_chain: skipped,
                    seq: skipped_seq,
                    read_pair_count: 0,
                    bsj_read_pair_count: 0,
                });
                switching_candidate_count += 1;
            }
        }

        circs.push(SimCirc {
            circ_id,
            chrom: tx.chrom.clone(),
            start,
            end,
            strand: tx.strand,
            gene_id: tx.gene_id.clone(),
            transcript_id: tx.transcript_id.clone(),
            isoforms,
            sampled_circ_coverage,
            read_pair_count,
            bsj_read_pair_count: 0,
            bsj_read_count: 0,
        });
    }
    Ok(circs)
}

/// Builds a per-(chrom, strand) gene interval index from annotation transcripts.
///
/// Only the full source transcript chains are indexed (not the
/// exclusivity-filtered linear chains) because reconciliation must describe the
/// complete annotated gene structure, matching the default mode where circ
/// sampling also reads the full transcript set.
fn build_gene_interval_index(
    transcripts: &[Transcript],
) -> HashMap<(String, char), Vec<GeneIntervals>> {
    let mut by_gene: BTreeMap<(String, char, String), Vec<(usize, usize)>> = BTreeMap::new();
    for tx in transcripts {
        by_gene
            .entry((tx.chrom.clone(), tx.strand, tx.gene_id.clone()))
            .or_default()
            .extend(tx.exons.iter().map(|exon| (exon.start, exon.end)));
    }
    let mut index: HashMap<(String, char), Vec<GeneIntervals>> = HashMap::new();
    for ((chrom, strand, gene_id), mut intervals) in by_gene {
        intervals.sort_unstable();
        let mut merged: Vec<(usize, usize)> = Vec::with_capacity(intervals.len());
        for (start, end) in intervals {
            if let Some(last) = merged.last_mut() {
                if start <= last.1.saturating_add(1) {
                    last.1 = last.1.max(end);
                    continue;
                }
            }
            merged.push((start, end));
        }
        let span_start = merged.first().expect("gene has exons").0;
        let span_end = merged.last().expect("gene has exons").1;
        index
            .entry((chrom, strand))
            .or_default()
            .push(GeneIntervals {
                gene_id,
                intervals: merged,
                span_start,
                span_end,
            });
    }
    index
}

/// Merges every annotated exon into per-chrom interval lists.
///
/// These lists back the circ-only (`*`) truth flag: an external circ exon is
/// circ-exclusive exactly when it overlaps no annotated exon record at all.
///
/// The overlap test is deliberately strand-agnostic even though gene
/// reconciliation is strand-aware: the documented `*` meaning is "absent from
/// `<prefix>.annotation.gtf`", and unstranded PE libraries cannot tell which
/// strand produced a covering read, so an antisense circ exon overlapped by a
/// sense transcript still receives linear background coverage.
fn merged_annotation_exons(transcripts: &[Transcript]) -> HashMap<String, Vec<(usize, usize)>> {
    let mut by_key: BTreeMap<String, Vec<(usize, usize)>> = BTreeMap::new();
    for tx in transcripts {
        by_key
            .entry(tx.chrom.clone())
            .or_default()
            .extend(tx.exons.iter().map(|exon| (exon.start, exon.end)));
    }
    let mut merged: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
    for (key, mut intervals) in by_key {
        intervals.sort_unstable();
        let mut flat: Vec<(usize, usize)> = Vec::with_capacity(intervals.len());
        for (start, end) in intervals {
            if let Some(last) = flat.last_mut() {
                if start <= last.1.saturating_add(1) {
                    last.1 = last.1.max(end);
                    continue;
                }
            }
            flat.push((start, end));
        }
        merged.insert(key, flat);
    }
    merged
}

/// Returns whether a closed interval overlaps merged sorted intervals.
///
/// Missing interval lists (annotation has no exons for that chrom/strand) mean
/// every external exon is circ-only, which is the honest truth interpretation.
fn interval_overlaps_merged(
    merged: Option<&Vec<(usize, usize)>>,
    start: usize,
    end: usize,
) -> bool {
    let Some(intervals) = merged else {
        return false;
    };
    let idx = intervals.partition_point(|&(_, interval_end)| interval_end < start);
    idx < intervals.len() && intervals[idx].0 <= end
}

/// Sums overlap bases between two merged sorted interval lists.
fn merged_overlap_bases(a: &[(usize, usize)], b: &[(usize, usize)]) -> usize {
    let mut total = 0usize;
    let mut j = 0usize;
    for &(a_start, a_end) in a {
        while j < b.len() && b[j].1 < a_start {
            j += 1;
        }
        let mut k = j;
        while k < b.len() && b[k].0 <= a_end {
            total += (a_end.min(b[k].1) + 1).saturating_sub(a_start.max(b[k].0));
            k += 1;
        }
    }
    total
}

/// Resolves one external circ locus to the best-overlap annotated gene.
///
/// Matching requires the same chrom and strand and strictly positive exon
/// overlap; ties resolve to the lexicographically smallest gene id so results
/// stay deterministic when overlapping genes share the locus.
fn match_circ_locus_gene(
    locus: &CircCatalogLocus,
    gene_index: &HashMap<(String, char), Vec<GeneIntervals>>,
) -> Option<(String, usize)> {
    let genes = gene_index.get(&(locus.chrom.clone(), locus.strand))?;
    let circ_intervals: Vec<(usize, usize)> = locus
        .isoforms
        .iter()
        .flat_map(|iso| iso.exons.iter().copied())
        .collect();
    let mut circ_merged: Vec<(usize, usize)> = Vec::with_capacity(circ_intervals.len());
    for (start, end) in circ_intervals {
        if let Some(last) = circ_merged.last_mut() {
            if start <= last.1.saturating_add(1) {
                last.1 = last.1.max(end);
                continue;
            }
        }
        circ_merged.push((start, end));
    }
    let locus_start = circ_merged.first().expect("validated nonempty").0;
    let locus_end = circ_merged.last().expect("validated nonempty").1;
    let mut best: Option<(String, usize)> = None;
    for gene in genes {
        if gene.span_end < locus_start || gene.span_start > locus_end {
            continue;
        }
        let overlap = merged_overlap_bases(&circ_merged, &gene.intervals);
        if overlap == 0 {
            continue;
        }
        let better = match &best {
            None => true,
            Some((_, best_overlap)) => {
                overlap > *best_overlap
                    || (overlap == *best_overlap && gene.gene_id < best.as_ref().unwrap().0)
            }
        };
        if better {
            best = Some((gene.gene_id.clone(), overlap));
        }
    }
    best
}

/// Builds simulated circRNAs from external loci reconciled against `--anno`.
///
/// Exon overlap decides circ-only (`*`) truth flags and host-gene identity,
/// per-locus coverage/read-pair counts reuse the default sampling formulas
/// (depth sized by the longest isoform), and read generation itself is shared
/// with the default mode because `SimIsoform.seq` plus the exon source map is
/// the established abstraction boundary. Unmatched loci either fail the run or
/// become circ-only loci depending on `--allow-unmatched-circ`.
/// Expands one locus with synthetic exon-skipping isoform variants.
///
/// Variants are built from the longest input chain by dropping 1..=2 internal
/// exons (never the first/last exon, so BSJ boundaries are preserved and every
/// variant keeps the same BSJ as the base structure). Deterministic under
/// `--seed`; variants must be chain-distinct and at least `min_len` bp.
fn expand_locus_isoforms(
    locus: &mut CircCatalogLocus,
    max_extra: usize,
    min_len: usize,
    rng: &mut Lcg64,
) {
    let Some((_base_idx, base_exons)) = locus
        .isoforms
        .iter()
        .enumerate()
        .max_by_key(|(_, iso)| iso.exons.iter().map(|e| e.1 - e.0 + 1).sum::<usize>())
        .map(|(idx, iso)| (idx, iso.exons.clone()))
    else {
        return;
    };
    if base_exons.len() < 3 {
        return;
    }
    let skippable: Vec<usize> = (1..base_exons.len() - 1).collect();
    let mut existing: std::collections::HashSet<Vec<(usize, usize)>> =
        locus.isoforms.iter().map(|iso| iso.exons.clone()).collect();
    let mut added = 0usize;
    let mut attempts = 0usize;
    let max_skips = skippable.len().min(2);
    while added < max_extra && attempts < max_extra * 8 {
        attempts += 1;
        let skip_count = 1 + rng.gen_range(max_skips);
        let mut order = skippable.clone();
        for i in (1..order.len()).rev() {
            order.swap(i, rng.gen_range(i + 1));
        }
        let skip: std::collections::HashSet<usize> =
            order.iter().take(skip_count).copied().collect();
        let variant: Vec<(usize, usize)> = base_exons
            .iter()
            .enumerate()
            .filter_map(|(idx, exon)| (!skip.contains(&idx)).then_some(*exon))
            .collect();
        let total: usize = variant.iter().map(|(s, e)| e - s + 1).sum();
        if total < min_len || existing.contains(&variant) {
            continue;
        }
        existing.insert(variant.clone());
        locus.isoforms.push(CircCatalogIsoform {
            transcript_id: format!("{}.syn{}", locus.gene_id, added + 1),
            exons: variant,
        });
        added += 1;
    }
}

fn build_circs_from_annotation(
    mut loci: Vec<CircCatalogLocus>,
    bsj_by_locus: &HashMap<String, u64>,
    annotation: &AnnotationModel,
    reference: &HashMap<String, String>,
    args: &SimulateArgs,
    rng: &mut Lcg64,
) -> Result<Vec<SimCirc>> {
    let gene_index = build_gene_interval_index(&annotation.transcripts);
    let annotation_exons = merged_annotation_exons(&annotation.transcripts);

    let matches: Vec<Option<(String, usize)>> = loci
        .iter()
        .map(|locus| match_circ_locus_gene(locus, &gene_index))
        .collect();
    let unmatched: Vec<&str> = loci
        .iter()
        .zip(&matches)
        .filter_map(|(locus, matched)| matched.is_none().then_some(locus.gene_id.as_str()))
        .collect();
    if !unmatched.is_empty() && !args.allow_novel_loci {
        let preview: Vec<&str> = unmatched.iter().copied().take(20).collect();
        bail!(
            "{} circ loci could not be matched to --anno genes by (chrom, strand, exon overlap); first: {:?}. Pass --allow-unmatched-circ to simulate them as circ-only loci",
            unmatched.len(),
            preview
        );
    }
    let matched_count = loci.len() - unmatched.len();
    // kv-style plan lines keep the label within the shared 17-char column so
    // calibration output lines up with the startup parameter block.
    log_kv(
        "CIRI-long GTF",
        &format!(
            "Loaded {} circRNAs ({} genic, {} intergenic)",
            loci.len(),
            matched_count,
            unmatched.len()
        ),
    );

    // Multi-isoform expansion: synthetically enrich selected loci with exon
    // skipping variants so multi-isoform assembly benchmarks are not capped by
    // the input catalog's own multi-isoform rate. `--multi-isoform-ratio`
    // specifies the fraction of loci to expand.
    let loci_multi_count = if args.multi_isoform_ratio > 0.0 {
        ((loci.len() as f64) * args.multi_isoform_ratio).ceil() as usize
    } else {
        0
    };
    if loci_multi_count > 0 && args.max_isoforms.saturating_sub(1) > 0 {
        let n_select = loci_multi_count.min(loci.len());
        let mut order: Vec<usize> = (0..loci.len()).collect();
        for i in (1..order.len()).rev() {
            order.swap(i, rng.gen_range(i + 1));
        }
        let selected: std::collections::HashSet<usize> = order.into_iter().take(n_select).collect();
        for (idx, locus) in loci.iter_mut().enumerate() {
            if selected.contains(&idx) {
                expand_locus_isoforms(
                    locus,
                    args.max_isoforms.saturating_sub(1),
                    args.read_len,
                    rng,
                );
            }
        }
        let expanded = loci.iter().filter(|l| l.isoforms.len() >= 2).count();
        log_kv(
            "Isoform expansion",
            &format!(
                "simulated extra isoforms for {} loci, now total {} loci with >=2 isoforms",
                n_select, expanded
            ),
        );
    }

    // Per-locus expression weighting: depth comes from the CIRI-long
    // `bsj_reads` attribute (real observed junction reads), falling back to
    // uniform `--circ-coverage` for loci without the attribute. This replaces
    // the retired `--bsj-collapse-info` two-file path with the single-GTF
    // contract documented in README's CIRI-long section.
    let raw_depths: Vec<f64> = loci
        .iter()
        .map(|locus| {
            let reads = bsj_by_locus
                .get(locus.gene_id.as_str())
                .copied()
                .unwrap_or(args.circ_coverage as u64) as f64;
            reads.max(1.0)
        })
        .collect();
    // `--bsj-fraction` calibration: solve one global depth multiplier so the
    // planned BSJ read pairs land at the requested fraction of the fixed
    // `--total-size` pair budget. Expected BSJ pairs scale linearly with depth
    // (pair counts are linear and the per-pair boundary-crossing probability
    // depends only on isoform length), so a single closed-form solve is exact
    // up to pair-count rounding. `bsj_pair_probability` integrates the
    // simulator's real insert model on the longest-isoform length, the same
    // locus convention as `circular_pair_count`, so planning stays consistent
    // with the pair budget.
    let global_depth_scale = match args.bsj_fraction {
        Some(fraction) => {
            let total_target_pairs =
                ((args.total_size_gbp() * 1e9) / (2.0 * args.read_len as f64)).floor();
            let mut unit_bsj_pairs = 0.0f64;
            for (locus, &raw) in loci.iter().zip(&raw_depths) {
                let longest = locus_longest_isoform_len(locus);
                unit_bsj_pairs += circular_pair_count(longest, raw, args.read_len) as f64
                    * bsj_pair_probability(longest, args.read_len, args);
            }
            if unit_bsj_pairs <= 0.0 {
                bail!(
                    "--bsj-fraction calibration planned 0 BSJ read pairs; check that the --ciri-long GTF carries usable loci"
                );
            }
            let scale = fraction * total_target_pairs / unit_bsj_pairs;
            log_kv(
                "BSJ fraction",
                &format!(
                    "simulating {:.2}% BSJ pairs ({} total pairs, scaling factor {:.6})",
                    fraction * 100.0,
                    total_target_pairs as u64,
                    scale
                ),
            );
            scale
        }
        None => 1.0,
    };

    let mut circs = Vec::with_capacity(loci.len());
    for (locus_idx, (locus, matched_gene)) in loci.into_iter().zip(matches.into_iter()).enumerate()
    {
        let exon_intervals = annotation_exons.get(&locus.chrom);
        let mut isoforms = Vec::with_capacity(locus.isoforms.len());
        let mut longest_isoform_len = 0usize;
        for iso in &locus.isoforms {
            let exon_chain: Vec<Exon> = iso
                .exons
                .iter()
                .map(|&(start, end)| Exon {
                    start,
                    end,
                    // Circ-only exons keep the default-mode `*` semantics:
                    // absent from the linear annotation written for `ciri`.
                    exclusive: !interval_overlaps_merged(exon_intervals, start, end),
                })
                .collect();
            // Bounds were validated at parse time, so slicing cannot fail here.
            let seq = isoform_sequence(reference, &locus.chrom, locus.strand, &exon_chain)?;
            longest_isoform_len = longest_isoform_len.max(seq.len());
            isoforms.push(SimIsoform {
                isoform_id: iso.transcript_id.clone(),
                exon_chain,
                seq,
                read_pair_count: 0,
                bsj_read_pair_count: 0,
            });
        }
        let sampled_circ_coverage = raw_depths[locus_idx] * global_depth_scale;
        // Depth follows the longest isoform so multi-isoform loci keep the same
        // circRNA-level coverage meaning as the default window-based model.
        let read_pair_count =
            circular_pair_count(longest_isoform_len, sampled_circ_coverage, args.read_len);
        let start = isoforms
            .iter()
            .map(|iso| {
                iso.exon_chain
                    .iter()
                    .map(|exon| exon.start)
                    .min()
                    .expect("validated")
            })
            .min()
            .expect("locus keeps at least one isoform");
        let end = isoforms
            .iter()
            .map(|iso| {
                iso.exon_chain
                    .iter()
                    .map(|exon| exon.end)
                    .max()
                    .expect("validated")
            })
            .max()
            .expect("locus keeps at least one isoform");
        circs.push(SimCirc {
            circ_id: locus.gene_id.clone(),
            chrom: locus.chrom.clone(),
            start,
            end,
            strand: locus.strand,
            gene_id: matched_gene
                .map(|(gene_id, _)| gene_id)
                .unwrap_or_else(|| locus.gene_id.clone()),
            transcript_id: locus.gene_id.clone(),
            isoforms,
            sampled_circ_coverage,
            read_pair_count,
            bsj_read_pair_count: 0,
            bsj_read_count: 0,
        });
    }
    // The plan line is printed before any FASTQ output so calibration runs
    // can read the exact pair budget from stderr without generating reads.
    // The planned BSJ estimate uses the same longest-isoform/mean-insert
    // approximation as the `--bsj-fraction` solve, so the two stderr lines
    // stay directly comparable.
    let planned_circ_pairs: usize = circs.iter().map(|circ| circ.read_pair_count).sum();
    let planned_bsj_pairs: f64 = circs
        .iter()
        .map(|circ| {
            let longest = circ
                .isoforms
                .iter()
                .map(|iso| iso.seq.len())
                .max()
                .unwrap_or(0);
            circ.read_pair_count as f64 * bsj_pair_probability(longest, args.read_len, args)
        })
        .sum();
    // The BSJ share answers "how much of the circular plan yields BSJ
    // evidence"; it is the theoretical ceiling for the post-run BSJ feature
    // fraction and comes from the same insert model as the calibration.
    let bsj_share = if planned_circ_pairs > 0 {
        planned_bsj_pairs / planned_circ_pairs as f64 * 100.0
    } else {
        0.0
    };
    log_kv(
        "circRNA reads",
        &format!(
            "planned {} circRNA-derived read pairs across {} loci, ~{} ({:.1}%) BSJ pairs",
            planned_circ_pairs,
            circs.len(),
            planned_bsj_pairs as u64,
            bsj_share
        ),
    );
    Ok(circs)
}

/// Returns the longest isoform sequence length for one circ locus.
///
/// Planning (pair counts and the `--bsj-fraction` solve) follows the longest
/// isoform so multi-isoform loci keep the same circRNA-level coverage meaning
/// as the default window-based model.
fn locus_longest_isoform_len(locus: &CircCatalogLocus) -> usize {
    locus
        .isoforms
        .iter()
        .map(|iso| {
            iso.exons
                .iter()
                .map(|exon| exon.1 - exon.0 + 1)
                .sum::<usize>()
        })
        .max()
        .unwrap_or(0)
}

/// Estimates the per-pair BSJ probability for one circular isoform length.
///
/// Thin wrapper over the shared EM capture model (`crate::em`) so the
/// simulator's `--bsj-fraction` calibration and the isoform EM quantification
/// integrate the same insert distribution and can never drift apart.
fn bsj_pair_probability(iso_len: usize, read_len: usize, args: &SimulateArgs) -> f64 {
    let params = crate::em::InsertModelParams::from_simulator(
        read_len,
        args.insert_len,
        args.insert_sd,
        args.insert_len_minor,
        args.insert_sd_minor,
        args.minor_insert_fraction,
    );
    crate::em::bsj_pair_probability(iso_len, &params)
}

/// Chooses an isoform while keeping low-depth truth tables inspectable.
///
/// Single-sample simulation preserves the original uniform behavior. Multi-sample
/// simulation passes explicit usage weights, and this helper first emits one
/// read for every active isoform so the truth table exposes minor isoforms
/// before switching to weighted random sampling.
fn choose_isoform_for_pair(
    circ: &SimCirc,
    usage: Option<&SampleCircUsage>,
    pair_idx: usize,
    rng: &mut Lcg64,
) -> usize {
    let Some(usage) = usage else {
        return if pair_idx < circ.isoforms.len() {
            pair_idx
        } else {
            rng.gen_range(circ.isoforms.len())
        };
    };
    let active: Vec<usize> = usage
        .weights
        .iter()
        .enumerate()
        .filter_map(|(idx, &weight)| (weight > 0.0).then_some(idx))
        .collect();
    if let Some(&idx) = active.get(pair_idx) {
        return idx;
    }
    let total: f64 = usage.weights.iter().sum();
    if total <= 0.0 {
        return 0;
    }
    let mut draw = rng.gen_f64() * total;
    for (idx, &weight) in usage.weights.iter().enumerate() {
        if weight <= 0.0 {
            continue;
        }
        if draw < weight {
            return idx;
        }
        draw -= weight;
    }
    usage.weights.len().saturating_sub(1)
}

/// One staged read triplet ready for [`shuffle::PairShuffleSink::push`].
struct StagedTriplet {
    r1: String,
    r2: String,
    truth: String,
}

/// Per-locus, per-sample counter deltas from parallel circular generation.
///
/// The serial applier folds these into the per-sample `SimCirc` clone so
/// `write_isoform_truth` and the run summary keep seeing exactly the counters
/// the old sequential generator maintained.
struct CircLocusCounts {
    iso_pairs: Vec<usize>,
    iso_bsj_pairs: Vec<usize>,
    circ_bsj_pairs: usize,
    circ_bsj_reads: usize,
}

/// Generates one circular locus sub-task (a bounded pair range) for ONE sample.
///
/// Parallel unit of the RNG v2 contract: `rng` is a salted per-locus stream
/// (`stream_seed`), so tasks are independent across threads and across
/// samples, and every sample of one locus runs inside the same task to keep
/// switching usage profiles paired. Read ids are pre-assigned from
/// `read_id_base + pair_idx` (planned counts are known upstream), so no
/// shared counter exists. Pure function — counter deltas are returned for the
/// serial applier instead of mutating `circ`. Isoform source maps are built
/// once per locus task; the old sequential generator rebuilt them per pair,
/// which profiling showed dominated generation time.
fn generate_circular_locus(
    circ: &SimCirc,
    usage: Option<&SampleCircUsage>,
    args: &SimulateArgs,
    pair_offset: usize,
    pair_len: usize,
    read_id_base: usize,
    rng: &mut Lcg64,
) -> (Vec<StagedTriplet>, CircLocusCounts) {
    let qual = "I".repeat(args.read_len);
    let source_maps: Vec<Vec<SourceBase>> = circ
        .isoforms
        .iter()
        .map(|iso| source_map_for_exons(&iso.exon_chain, circ.strand))
        .collect();
    let mut triplets = Vec::with_capacity(pair_len);
    let mut counts = CircLocusCounts {
        iso_pairs: vec![0; circ.isoforms.len()],
        iso_bsj_pairs: vec![0; circ.isoforms.len()],
        circ_bsj_pairs: 0,
        circ_bsj_reads: 0,
    };
    for local_idx in 0..pair_len {
        let pair_idx = pair_offset + local_idx;
        let iso_idx = choose_isoform_for_pair(circ, usage, pair_idx, rng);
        let iso = &circ.isoforms[iso_idx];
        let seq_len = iso.seq.len();
        let source_map = &source_maps[iso_idx];
        let insert_len = sample_circular_insert_len(seq_len, args, rng);
        let r1_start = rng.gen_range(seq_len);
        let r2_start = (r1_start + insert_len.saturating_sub(args.read_len)) % seq_len;
        let r1_template = circular_slice(&iso.seq, r1_start, args.read_len);
        let r2_template = circular_slice(&iso.seq, r2_start, args.read_len);
        let r1_seq = mutate_read(&r1_template, args.error_rate, rng);
        let r2_seq = mutate_read(&revcomp(&r2_template), args.error_rate, rng);
        let r1_segments = format_segments(source_map, circ.strand, r1_start, args.read_len, true);
        let r2_segments = format_segments(source_map, circ.strand, r2_start, args.read_len, true);
        let is_bsj = r1_segments.is_bsj || r2_segments.is_bsj;
        let pair_crosses_boundary = crosses_boundary(r1_start, insert_len, seq_len);
        // Simulator truth is restricted to read-level observable evidence.
        // A read crossing the BSJ is already `bsj`; there is no separate
        // truth-side `backward` bucket. Non-BSJ circular-origin fragments
        // become `outward` only when their pair orientation is observable.
        let is_outward = !is_bsj
            && pair_crosses_boundary
            && is_outward_facing_truth(source_map, circ.strand, r1_start, r2_start, args.read_len);
        let is_circular = is_bsj || is_outward;
        let truth_type = if is_bsj {
            "bsj"
        } else if is_outward {
            "outward"
        } else {
            "forward"
        };
        let read_id = format!("sim:{}", read_id_base + local_idx);
        let metadata = format!(
            "read_kind=circ circ_id={} isoform_id={} insert_len={}",
            circ.circ_id, iso.isoform_id, insert_len
        );
        let r1_record = fastq_record(&format!("{read_id}/1"), &r1_seq, &qual, &metadata);
        let r2_record = fastq_record(&format!("{read_id}/2"), &r2_seq, &qual, &metadata);
        let truth_record = format!(
            "{read_id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{truth_type}\n",
            circ.circ_id,
            circ.chrom,
            circ.start,
            circ.end,
            circ.strand,
            iso.isoform_id,
            usize::from(is_circular),
            usize::from(is_bsj),
            r1_segments.text,
            usize::from(r1_segments.is_bsj),
            r2_segments.text,
            usize::from(r2_segments.is_bsj)
        );
        triplets.push(StagedTriplet {
            r1: r1_record,
            r2: r2_record,
            truth: truth_record,
        });
        counts.iso_pairs[iso_idx] += 1;
        if is_bsj {
            counts.iso_bsj_pairs[iso_idx] += 1;
            counts.circ_bsj_pairs += 1;
            counts.circ_bsj_reads +=
                usize::from(r1_segments.is_bsj) + usize::from(r2_segments.is_bsj);
        }
    }
    (triplets, counts)
}

/// Folds one parallel locus task's counter deltas into a per-sample circ clone.
fn apply_circ_locus_counts(circ: &mut SimCirc, counts: &CircLocusCounts) {
    for (iso, &pairs) in circ.isoforms.iter_mut().zip(&counts.iso_pairs) {
        iso.read_pair_count += pairs;
    }
    for (iso, &pairs) in circ.isoforms.iter_mut().zip(&counts.iso_bsj_pairs) {
        iso.bsj_read_pair_count += pairs;
    }
    circ.bsj_read_pair_count += counts.circ_bsj_pairs;
    circ.bsj_read_count += counts.circ_bsj_reads;
}

/// Shared read-only caches for parallel linear chunk generation.
///
/// Hoisted out of the per-pair loop: the old sequential generator rebuilt
/// these per sample, and per-chunk clones would multiply the annotation's
/// exon bases by the worker count. Chunks share these read-only caches.
struct LinearChunkCaches<'a> {
    usable: Vec<&'a Transcript>,
    sequences: Vec<String>,
    source_maps: Vec<Vec<SourceBase>>,
}

fn build_linear_chunk_caches<'a>(
    transcripts: &'a [Transcript],
    reference: &HashMap<String, String>,
) -> Result<LinearChunkCaches<'a>> {
    let usable: Vec<&Transcript> = transcripts
        .iter()
        .filter(|tx| tx.exons.len() >= 2)
        .collect();
    if usable.is_empty() {
        bail!("no usable transcripts for linear read simulation");
    }
    let sequences = usable
        .iter()
        .map(|tx| isoform_sequence(reference, &tx.chrom, tx.strand, &tx.exons))
        .collect::<Result<Vec<_>>>()?;
    let source_maps = usable
        .iter()
        .map(|tx| source_map_for_exons(&tx.exons, tx.strand))
        .collect();
    Ok(LinearChunkCaches {
        usable,
        sequences,
        source_maps,
    })
}

/// Generates one bounded linear chunk for ONE sample.
///
/// Parallel unit of the RNG v2 linear phase: transcript selection per attempt
/// stays the first rng draw (same rule as the old sequential loop), so a
/// salted per-chunk stream keeps the sampling distribution over an
/// independent realization. Read ids run `read_id_base .. +emitted`; a chunk
/// may emit fewer than `chunk_target` pairs after its rejection-sampling
/// attempt cap — the caller sums emitted counts across chunks and keeps the
/// global shortfall bail, so id blocks stay unique even with gaps.
fn generate_linear_chunk(
    caches: &LinearChunkCaches,
    args: &SimulateArgs,
    read_id_base: usize,
    chunk_target: usize,
    rng: &mut Lcg64,
) -> Vec<StagedTriplet> {
    let qual = "I".repeat(args.read_len);
    let mut triplets = Vec::with_capacity(chunk_target);
    let mut emitted = 0usize;
    let mut attempts = 0usize;
    while emitted < chunk_target && attempts < chunk_target * 30 {
        attempts += 1;
        // Transcript selection must stay the first rng draw of the attempt so
        // shared caches do not change any sampling result.
        let tx_idx = rng.gen_range(caches.usable.len());
        let tx = caches.usable[tx_idx];
        let tx_seq = &caches.sequences[tx_idx];
        let source_map = &caches.source_maps[tx_idx];
        let insert_len = sample_insert_len(args, rng);
        if tx_seq.len() <= insert_len || insert_len < args.read_len {
            continue;
        }
        let start = rng.gen_range(tx_seq.len() - insert_len + 1);
        let r2_start = start + insert_len - args.read_len;
        let Some(r1_template) = linear_slice(tx_seq, start, args.read_len) else {
            continue;
        };
        let Some(r2_template) = linear_slice(tx_seq, r2_start, args.read_len) else {
            continue;
        };
        let r1_seq = mutate_read(r1_template, args.error_rate, rng);
        let r2_seq = mutate_read(&revcomp(r2_template), args.error_rate, rng);
        let r1_segments = format_segments(source_map, tx.strand, start, args.read_len, false);
        let r2_segments = format_segments(source_map, tx.strand, r2_start, args.read_len, false);
        let read_id = format!("sim:{}", read_id_base + emitted);
        let metadata = format!(
            "read_kind=linear gene_id={} transcript_id={} insert_len={}",
            tx.gene_id, tx.transcript_id, insert_len
        );
        let r1_record = fastq_record(&format!("{read_id}/1"), &r1_seq, &qual, &metadata);
        let r2_record = fastq_record(&format!("{read_id}/2"), &r2_seq, &qual, &metadata);
        let truth_record = format!(
            "{read_id}\tNA\t{}\tNA\tNA\t{}\tNA\t0\t0\t{}\t0\t{}\t0\tforward\n",
            tx.chrom, tx.strand, r1_segments.text, r2_segments.text
        );
        triplets.push(StagedTriplet {
            r1: r1_record,
            r2: r2_record,
            truth: truth_record,
        });
        emitted += 1;
    }
    triplets
}
/// Writes the circRNA/isoform truth table after read counts are known.
fn write_isoform_truth(circs: &[SimCirc], prefix: &str) -> Result<()> {
    let mut writer = BufWriter::new(File::create(prefixed_path(prefix, ".isoforms.tsv"))?);
    writeln!(
        writer,
        "circ_id\tchrom\tstart\tend\tstrand\tgene_id\ttranscript_id\tcoverage\tread_cnt\tbsj_read_cnt\tisoform_cnt\tisoform_exons\tisoform_len\tisoform_read_cnt\tisoform_bsj_read_cnt"
    )?;
    for circ in circs {
        let isoform_exons = circ
            .isoforms
            .iter()
            .map(|iso| {
                format!(
                    "{}={}",
                    iso.isoform_id,
                    exon_chain_string(&iso.exon_chain, circ.strand)
                )
            })
            .collect::<Vec<_>>()
            .join(";");
        let isoform_len = circ
            .isoforms
            .iter()
            .map(|iso| format!("{}={}", iso.isoform_id, iso.seq.len()))
            .collect::<Vec<_>>()
            .join(";");
        let isoform_read_cnt = circ
            .isoforms
            .iter()
            .map(|iso| format!("{}={}", iso.isoform_id, iso.read_pair_count))
            .collect::<Vec<_>>()
            .join(";");
        let isoform_bsj_read_cnt = circ
            .isoforms
            .iter()
            .map(|iso| format!("{}={}", iso.isoform_id, iso.bsj_read_pair_count))
            .collect::<Vec<_>>()
            .join(";");
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            circ.circ_id,
            circ.chrom,
            circ.start,
            circ.end,
            circ.strand,
            circ.gene_id,
            circ.transcript_id,
            circ.sampled_circ_coverage,
            circ.read_pair_count,
            circ.bsj_read_pair_count,
            circ.isoforms.len(),
            isoform_exons,
            isoform_len,
            isoform_read_cnt,
            isoform_bsj_read_cnt
        )?;
    }
    Ok(())
}

/// Builds sample-level isoform usage weights for matched multi-sample simulation.
///
/// Two-sample mode keeps all structures fixed and flips the major isoform for
/// the first `switching_event` two-isoform circRNAs. The switching set is based
/// Builds per-sample isoform usage profiles with randomized, seed-reproducible
/// usage patterns.
///
/// Switching loci draw a dominant isoform per sample without replacement, so
/// every requested switching event is a guaranteed major flip between samples,
/// and the dominant fraction is drawn per sample from
/// `[SWITCHING_DOMINANT_MIN, SWITCHING_DOMINANT_MAX]`; the remaining mass is
/// split randomly across the other isoforms. Non-switching multi-isoform loci
/// keep one major across samples with a randomized dominant fraction
/// (`[NON_SWITCHING_MAJOR_MIN, NON_SWITCHING_MAJOR_MAX]`), acting as the
/// no-switch control group. Single-isoform loci always carry weight 1.
#[allow(clippy::too_many_arguments)]
fn build_sample_usage_profiles(
    circs: &[SimCirc],
    prefixes: &[String],
    switching_event: usize,
    rng: &mut Lcg64,
    // Overrides the built-in non-switching major weight range; None keeps the
    // constants so the two-sample switching fixtures stay byte-compatible.
    major_range: Option<(f64, f64)>,
) -> Vec<SampleUsageProfile> {
    let switching_ids: BTreeSet<String> = circs
        .iter()
        .filter(|circ| circ.isoforms.len() >= 2)
        .take(switching_event)
        .map(|circ| circ.circ_id.clone())
        .collect();

    // Draw all samples' weight vectors per locus together so cross-sample
    // dominance flips stay coordinated.
    let weights_per_circ: Vec<Vec<Vec<f64>>> = circs
        .iter()
        .map(|circ| {
            let n = circ.isoforms.len();
            if n <= 1 {
                return vec![vec![1.0]; prefixes.len()];
            }
            if switching_ids.contains(&circ.circ_id) {
                let mut dominants: Vec<usize> = (0..n).collect();
                for i in (1..dominants.len()).rev() {
                    dominants.swap(i, rng.gen_range(i + 1));
                }
                (0..prefixes.len())
                    .map(|sample_idx| {
                        let dominant = dominants[sample_idx % dominants.len()];
                        let w = SWITCHING_DOMINANT_MIN
                            + rng.gen_f64() * (SWITCHING_DOMINANT_MAX - SWITCHING_DOMINANT_MIN);
                        let mut weights = vec![0.0; n];
                        weights[dominant] = w;
                        let mut rest: Vec<f64> = (0..n - 1).map(|_| rng.gen_f64()).collect();
                        let rest_total: f64 = rest.iter().sum();
                        for weight in weights.iter_mut() {
                            if *weight == 0.0 {
                                *weight = (1.0 - w) * rest[0] / rest_total;
                                rest.remove(0);
                            }
                        }
                        weights
                    })
                    .collect()
            } else {
                let (major_min, major_max) =
                    major_range.unwrap_or((NON_SWITCHING_MAJOR_MIN, NON_SWITCHING_MAJOR_MAX));
                let w = major_min + rng.gen_f64() * (major_max - major_min);
                let minor = (1.0 - w) / (n - 1) as f64;
                let mut weights = vec![minor; n];
                weights[0] = w;
                vec![weights; prefixes.len()]
            }
        })
        .collect();

    prefixes
        .iter()
        .enumerate()
        .map(|(sample_idx, prefix)| {
            let by_circ = circs
                .iter()
                .enumerate()
                .map(|(circ_idx, _circ)| SampleCircUsage {
                    weights: weights_per_circ[circ_idx][sample_idx].clone(),
                })
                .collect();
            SampleUsageProfile {
                prefix: prefix.clone(),
                by_circ,
            }
        })
        .collect()
}

/// Writes one usage truth table per simulated sample.
///
/// Switching events are intentionally not materialized as a separate truth file.
/// Downstream evaluation should compare these per-sample usage tables and infer
/// major isoform switching from the observed usage values.
fn write_sample_usage_truths(
    sample_circs: &[Vec<SimCirc>],
    profiles: &[SampleUsageProfile],
) -> Result<()> {
    for (sample, profile) in sample_circs.iter().zip(profiles) {
        let mut writer =
            BufWriter::new(File::create(prefixed_path(&profile.prefix, ".usage.tsv"))?);
        writeln!(
            writer,
            "circ_id\tchrom\tstart\tend\tstrand\tisoform_id\tusage\tread_cnt\tbsj_read_cnt"
        )?;
        for circ in sample {
            let total = circ.read_pair_count.max(1) as f64;
            for iso in &circ.isoforms {
                let usage = iso.read_pair_count as f64 / total;
                writeln!(
                    writer,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}",
                    circ.circ_id,
                    circ.chrom,
                    circ.start,
                    circ.end,
                    circ.strand,
                    iso.isoform_id,
                    usage,
                    iso.read_pair_count,
                    iso.bsj_read_pair_count
                )?;
            }
        }
        writer.flush()?;
    }
    Ok(())
}

/// Ensures the user arguments describe a feasible simulation.
fn validate_args(args: &SimulateArgs) -> Result<()> {
    if args.out_prefixes.is_empty() {
        bail!("at least one -o/--out prefix is required");
    }
    if args.out_prefixes.len() > 2 {
        bail!("multi-sample simulator currently supports one or two -o/--out prefixes");
    }
    if args.switching_event > 0 && args.out_prefixes.len() < 2 {
        bail!("--switching-event requires two -o/--out prefixes");
    }
    let mut seen_prefixes = HashSet::new();
    for prefix in &args.out_prefixes {
        if prefix.is_empty() {
            bail!("output prefixes must not be empty");
        }
        if !seen_prefixes.insert(prefix) {
            bail!("duplicate output prefix: {prefix}");
        }
    }
    if args.circ_count == 0 {
        bail!("--circ-count must be > 0");
    }
    if args.read_len == 0 {
        bail!("--read-len must be > 0");
    }
    if args.insert_len < args.read_len {
        bail!("--insert-len must be >= --read-len");
    }
    if args.insert_len_minor < args.read_len {
        bail!("--insert-len-minor must be >= --read-len");
    }
    if args.insert_sd < 0.0 || args.insert_sd_minor < 0.0 {
        bail!("insert standard deviations must be >= 0");
    }
    if !(0.0..=1.0).contains(&args.minor_insert_fraction) {
        bail!("--minor-insert-fraction must be in [0, 1]");
    }
    if args.circ_coverage < 0.0 || args.linear_coverage < 0.0 {
        bail!("coverage values must be >= 0");
    }
    if args.total_size_gbp() < 0.0 {
        bail!("--total-size must be >= 0");
    }
    if let Some(fraction) = args.bsj_fraction {
        if !(0.0 < fraction && fraction <= 1.0) {
            bail!("--bsj-fraction must be in (0, 1], got {fraction}");
        }
        if args.ciri_long.is_none() {
            bail!("--bsj-fraction requires --ciri-long mode: per-locus expression weighting is only defined for CIRI-long GTFs");
        }
        if args.total_size_gbp() <= 0.0 {
            bail!("--bsj-fraction requires --total-size so the total pair budget is fixed");
        }
    }
    if args.scale < 0.0 {
        bail!("--scale must be >= 0");
    }
    if !(0.0..=1.0).contains(&args.error_rate) {
        bail!("--error-rate must be in [0, 1]");
    }
    if !(0.0..=1.0).contains(&args.exon_exclusive_rate) {
        bail!("--exon-exclusive-rate must be in [0, 1]");
    }
    Ok(())
}

/// Loads annotation/reference data, simulates reads, and writes all formal outputs.
///
/// The simulator is run through the dedicated `ciri-simulator` binary in normal
/// use, but this function keeps the generator callable from module tests without
/// shelling out to a subprocess.
pub fn run(args: SimulateArgs) -> Result<SimulationSummary> {
    validate_args(&args)?;
    log_kv("Reference FASTA", &args.ref_fasta);
    log_kv("Annotation GTF", &args.gtf);
    log_kv("Output sample", &args.out_prefixes.join(" "));
    if let Some(catalog) = &args.ciri_long {
        log_kv("CIRI-long GTF", catalog);
    } else {
        log_kv("circRNA number", &args.circ_count.to_string());
    }
    log_kv("circRNA coverage", &format!("{}", args.circ_coverage));
    log_kv("Linear coverage", &format!("{}", args.linear_coverage));
    log_kv("Switching events", &args.switching_event.to_string());
    let fastq_compressor = select_fastq_compressor()?;
    for prefix in &args.out_prefixes {
        if let Some(parent) = Path::new(prefix).parent() {
            if !parent.as_os_str().is_empty() {
                create_dir_all(parent)?;
            }
        }
    }

    let mut rng = Lcg64::new(args.seed);
    let mut fasta = FastaReader::new();
    fasta.read_fasta(&args.ref_fasta)?;
    // `--ciri-long` mode keeps the full linear annotation intact: no random
    // exclusive-exon deletion, so `.annotation.gtf` is the pruned `--anno` and
    // shared circ/linear exon coverage stays realistic.
    let exclusive_rate = if args.ciri_long.is_some() {
        0.0
    } else {
        args.exon_exclusive_rate
    };
    let annotation =
        read_annotation_model(&args.gtf, args.chrom.as_deref(), exclusive_rate, &mut rng)?;
    if annotation.transcripts.is_empty() {
        bail!("no exon-bearing transcripts found for the requested filter");
    }
    if annotation.linear_transcripts.is_empty() {
        bail!("no usable linear transcripts remain after circRNA-exclusive exon filtering");
    }

    let circs = if let Some(circ_gtf) = &args.ciri_long {
        let (loci, locus_bsj_reads) = read_circ_catalog_model(
            circ_gtf,
            &fasta.chr_tcga_map,
            args.chrom.as_deref(),
            args.read_len,
        )?;
        if loci.is_empty() {
            bail!("no usable circ loci found in circ GTF: {circ_gtf}");
        }
        let built = build_circs_from_annotation(
            loci,
            &locus_bsj_reads,
            &annotation,
            &fasta.chr_tcga_map,
            &args,
            &mut rng,
        )?;
        if built.is_empty() {
            bail!("no usable circ loci remain after validation in circ GTF: {circ_gtf}");
        }
        built
    } else {
        let circs = build_circs(
            &annotation.transcripts,
            &fasta.chr_tcga_map,
            &args,
            &mut rng,
        )?;
        if circs.is_empty() {
            bail!("no circRNAs could be built; try lowering --read-len or --circ-count");
        }
        circs
    };
    // Single-sample isoform imbalance (user request, 2026-11-25): reuse the
    // switching-profile machinery with switching_event=0 so every multi-isoform
    // locus takes the non-switching branch, drawing its dominant weight from
    // the caller-configured range instead of the built-in constants.
    let major_range = if args.major_usage_max > 0.0 || args.major_usage_min > 0.0 {
        if args.major_usage_min <= 0.0
            || args.major_usage_max < args.major_usage_min
            || args.major_usage_max > 1.0
        {
            bail!("--major-usage-min/--major-usage-max must satisfy 0 < min <= max <= 1");
        }
        Some((args.major_usage_min, args.major_usage_max))
    } else {
        None
    };
    let usage_profiles = if args.out_prefixes.len() > 1 {
        build_sample_usage_profiles(
            &circs,
            &args.out_prefixes,
            args.switching_event,
            &mut rng,
            None,
        )
    } else if let Some(range) = major_range {
        build_sample_usage_profiles(&circs, &args.out_prefixes, 0, &mut rng, Some(range))
    } else {
        Vec::new()
    };
    // Auto linear fill: convert the requested sequencing budget into a
    // per-sample read pair target and solve the linear transcript coverage
    // that fills the gap left by the planned circular reads. The solved
    // coverage bypasses Gaussian noise because `--target-total-gbp` is a
    // total-budget contract; sampling variance would silently break it.
    let auto_linear_coverage = if args.total_size_gbp() > 0.0 {
        let total_target_pairs =
            ((args.total_size_gbp() * 1e9) / (2.0 * args.read_len as f64)).floor() as usize;
        let circ_pairs: usize = circs.iter().map(|circ| circ.read_pair_count).sum();
        if circ_pairs >= total_target_pairs {
            bail!(
                "planned {circ_pairs} circular read pairs already exceed the --total-size budget of {total_target_pairs} pairs; raise the budget or lower --bsj-fraction"
            );
        }
        let linear_pairs_needed = total_target_pairs - circ_pairs;
        // Sum the same transcript list that `linear_pair_target` consumes so
        // the solved coverage reproduces the needed count after identical
        // rounding.
        let exon_bases: usize = annotation
            .linear_transcripts
            .iter()
            .flat_map(|tx| tx.exons.iter())
            .map(Exon::len)
            .sum();
        if exon_bases == 0 {
            bail!("no linear exon bases remain for linear background reads");
        }
        let coverage =
            linear_pairs_needed as f64 * (2.0 * args.read_len as f64) / exon_bases as f64;
        log_kv(
            "Linear coverage",
            &format!(
                "rescaled to {coverage:.4}x coverage to reach {:.1} Gbp ({} total: {} circular + {} linear)",
                args.total_size_gbp(),
                total_target_pairs,
                circ_pairs,
                linear_pairs_needed
            ),
        );
        Some(coverage)
    } else {
        None
    };

    // RNG v2 generation: per-sample emit state is created upfront, then
    // circular loci run in parallel (each locus task emits ALL samples so
    // switching usage profiles stay paired per locus), linear chunks run in
    // parallel per sample, and finalize/compress stay serial per sample.
    // Thread count never changes output bytes: task boundaries and the
    // serial push order are fixed formulas, and each task owns a salted
    // content stream (see the RNG v2 contract note above).
    let sample_count = args.out_prefixes.len();
    let threads = if args.threads == 0 {
        std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
    } else {
        args.threads.max(1)
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("build simulator thread pool")?;
    let circ_pair_total: usize = circs.iter().map(|circ| circ.read_pair_count).sum();

    let mut sample_circs = Vec::with_capacity(sample_count);
    let mut total_read_pairs = 0usize;
    let mut circ_read_pairs = 0usize;
    let mut linear_read_pairs = 0usize;
    let mut bsj_read_pairs = 0usize;
    let mut bsj_reads = 0usize;

    let mut sample_states: Vec<SampleEmit> = Vec::with_capacity(sample_count);
    for (sample_idx, prefix) in args.out_prefixes.iter().enumerate() {
        write_linear_annotation(&annotation, prefix)?;
        let r1_tmp_path = prefixed_path(prefix, "_1.fq.tmp");
        let r2_tmp_path = prefixed_path(prefix, "_2.fq.tmp");
        let r1_gz_path = prefixed_path(prefix, "_1.fq.gz");
        let r2_gz_path = prefixed_path(prefix, "_2.fq.gz");
        let r1_writer =
            BufWriter::with_capacity(STREAM_WRITE_BUFFER_BYTES, File::create(&r1_tmp_path)?);
        let r2_writer =
            BufWriter::with_capacity(STREAM_WRITE_BUFFER_BYTES, File::create(&r2_tmp_path)?);
        let mut read_truth = BufWriter::with_capacity(
            STREAM_WRITE_BUFFER_BYTES,
            File::create(prefixed_path(prefix, ".reads.tsv"))?,
        );
        writeln!(
            read_truth,
            "read_id\tcirc_id\tchrom\tstart\tend\tstrand\tisoform_id\tis_circular\tis_bsj\tr1_segments\tr1_is_bsj\tr2_segments\tr2_is_bsj\ttype"
        )?;
        // Deterministic output shuffling: a dedicated salted RNG reorders the
        // emitted triplets without touching the content sampling stream, so
        // BSJ reads are interleaved like a real library instead of clustering
        // at the file head (side-thread finding on the 24G run).
        let shuffle_rng = Lcg64::new(args.seed ^ SHUFFLE_RNG_SALT ^ (sample_idx as u64));
        // Scale buckets to the planned output: ~25k pairs per bucket keeps
        // finalize memory modest while the floor avoids an all-but-empty
        // staging fan-out on tiny fixtures and the cap keeps fds bounded even
        // when several simulator runs execute in parallel (cargo test).
        let shuffle_buckets = (circ_pair_total / 25_000).clamp(8, SHUFFLE_BUCKETS);
        let sink =
            shuffle::PairShuffleSink::new(&prefixed_path(prefix, ".shuffle_tmp"), shuffle_buckets)?;
        sample_states.push(SampleEmit {
            sample_idx,
            prefix: prefix.clone(),
            circs: circs.clone(),
            r1_tmp_path,
            r2_tmp_path,
            r1_gz_path,
            r2_gz_path,
            r1_writer,
            r2_writer,
            read_truth,
            shuffle_rng,
            sink,
            next_read_index: 1,
            linear_emitted: 0,
        });
    }

    let started = Instant::now();
    log_info("Generating circular reads...");
    // Fixed circular task grid: (circ locus, pair offset, pair length). Task
    // boundaries come from planned pair counts only, so any thread count
    // produces the same id blocks and the same push order.
    let mut circ_tasks: Vec<(usize, usize, usize)> = Vec::new();
    for (ci, circ) in circs.iter().enumerate() {
        let mut off = 0usize;
        while off < circ.read_pair_count {
            let len = TASK_PAIRS.min(circ.read_pair_count - off);
            circ_tasks.push((ci, off, len));
            off += len;
        }
    }
    let mut circ_task_bases = Vec::with_capacity(circ_tasks.len());
    {
        let mut acc = 1usize;
        for (_, _, len) in &circ_tasks {
            circ_task_bases.push(acc);
            acc += len;
        }
    }
    let circ_wave = (threads * 4).clamp(32, 2048);
    for wave_lo in (0..circ_tasks.len()).step_by(circ_wave) {
        let wave_hi = (wave_lo + circ_wave).min(circ_tasks.len());
        // Rayon collects the wave's results in fixed task order; the serial
        // push below keeps the `?`-propagated sink writes outside the install
        // closure, whose return type is `()`.
        let wave_results: Vec<(Vec<Vec<StagedTriplet>>, Vec<CircLocusCounts>)> =
            pool.install(|| {
                circ_tasks[wave_lo..wave_hi]
                    .par_iter()
                    .enumerate()
                    .map(|(wi, &(ci, off, len))| {
                        let circ = &circs[ci];
                        let mut per_sample = Vec::with_capacity(sample_count);
                        let mut counts = Vec::with_capacity(sample_count);
                        for sample_idx in 0..sample_count {
                            let mut rng = Lcg64::new(stream_seed(
                                args.seed,
                                LOCUS_STREAM_SALT,
                                ci,
                                sample_idx,
                            ));
                            let usage = usage_profiles
                                .get(sample_idx)
                                .and_then(|profile| profile.by_circ.get(ci));
                            let (triplets, counts_s) = generate_circular_locus(
                                circ,
                                usage,
                                &args,
                                off,
                                len,
                                circ_task_bases[wave_lo + wi],
                                &mut rng,
                            );
                            per_sample.push(triplets);
                            counts.push(counts_s);
                        }
                        (per_sample, counts)
                    })
                    .collect()
            });
        // Serial push in fixed task order: the shuffle-bucket assignment
        // stream and the per-sample truth order stay deterministic no matter
        // how the wave was scheduled.
        for (wi, (per_sample, counts)) in wave_results.into_iter().enumerate() {
            let (ci, _, len) = circ_tasks[wave_lo + wi];
            for (sample_idx, triplets) in per_sample.into_iter().enumerate() {
                let state = &mut sample_states[sample_idx];
                for triplet in &triplets {
                    state.sink.push(
                        &triplet.r1,
                        &triplet.r2,
                        &triplet.truth,
                        &mut state.shuffle_rng,
                    )?;
                }
                apply_circ_locus_counts(&mut state.circs[ci], &counts[sample_idx]);
                state.next_read_index += len;
            }
            let staged = sample_states[0].next_read_index - 1;
            if staged / READ_PROGRESS_INTERVAL != (staged - len) / READ_PROGRESS_INTERVAL {
                log_info(&format!(
                    "circular reads: {} pairs ({:.1}s)",
                    staged,
                    started.elapsed().as_secs_f64()
                ));
            }
        }
    }
    log_info("Generating linear reads...");

    // Shared read-only transcript caches: built once and reused by every
    // sample and chunk (the old generator rebuilt them per sample).
    let linear_caches =
        build_linear_chunk_caches(&annotation.linear_transcripts, &fasta.chr_tcga_map)?;
    let linear_wave = threads.max(1);
    let started_linear = Instant::now();
    for state in sample_states.iter_mut() {
        // Auto mode reuses one deterministic solved coverage for every sample
        // so each sample lands on the same pair budget; manual mode keeps
        // per-sample variability via a salted coverage stream (RNG v2: no
        // shared sequential stream exists anymore).
        let mut cov_rng = Lcg64::new(stream_seed(
            args.seed,
            LINEAR_COVERAGE_SALT,
            0,
            state.sample_idx,
        ));
        let sampled_linear_coverage = match auto_linear_coverage {
            Some(coverage) => coverage,
            None => sample_coverage(args.linear_coverage, args.scale, &mut cov_rng),
        };
        let target_pairs = linear_pair_target(
            &annotation.linear_transcripts,
            &args,
            sampled_linear_coverage,
        );
        if target_pairs == 0 {
            continue;
        }
        let n_tasks = target_pairs.div_ceil(TASK_PAIRS);
        let mut total_linear_emitted = 0usize;
        for wave_lo in (0..n_tasks).step_by(linear_wave) {
            let wave_hi = (wave_lo + linear_wave).min(n_tasks);
            let wave_results: Vec<Vec<StagedTriplet>> = pool.install(|| {
                (wave_lo..wave_hi)
                    .into_par_iter()
                    .map(|ti| {
                        let chunk_target = TASK_PAIRS.min(target_pairs - ti * TASK_PAIRS);
                        let mut rng = Lcg64::new(stream_seed(
                            args.seed,
                            LINEAR_TASK_SALT,
                            ti,
                            state.sample_idx,
                        ));
                        generate_linear_chunk(
                            &linear_caches,
                            &args,
                            circ_pair_total + 1 + ti * TASK_PAIRS,
                            chunk_target,
                            &mut rng,
                        )
                    })
                    .collect()
            });
            // Serial push in fixed task order (see circ phase note).
            for triplets in wave_results {
                for triplet in &triplets {
                    state.sink.push(
                        &triplet.r1,
                        &triplet.r2,
                        &triplet.truth,
                        &mut state.shuffle_rng,
                    )?;
                }
                state.next_read_index += triplets.len();
                total_linear_emitted += triplets.len();
                state.linear_emitted += triplets.len();
                if state.linear_emitted % READ_PROGRESS_INTERVAL == 0 {
                    log_info(&format!(
                        "linear reads: {} pairs ({:.1}s)",
                        state.linear_emitted,
                        started_linear.elapsed().as_secs_f64()
                    ));
                }
            }
        }
        if total_linear_emitted < target_pairs {
            bail!(
                "only emitted {total_linear_emitted} linear read pairs after rejection-sampling attempt caps; try reducing --insert-len or --linear-coverage"
            );
        }
    }
    for mut state in sample_states.into_iter() {
        // One finalize + compress pass per sample; generation phases above
        // already fanned out across samples, so the shuffle bar carries the
        // sample prefix to keep the per-sample rounds obvious.
        log_info(&format!("Shuffling {}", state.prefix));
        state.sink.finalize(
            &mut state.r1_writer,
            &mut state.r2_writer,
            &mut state.read_truth,
            &mut state.shuffle_rng,
        )?;
        log_info(&format!("Compressing {}", state.prefix));
        state.r1_writer.flush()?;
        state.r2_writer.flush()?;
        state.read_truth.flush()?;
        drop(state.r1_writer);
        drop(state.r2_writer);
        drop(state.read_truth);
        compress_fastq_to_gz(&state.r1_tmp_path, &state.r1_gz_path, fastq_compressor)?;
        compress_fastq_to_gz(&state.r2_tmp_path, &state.r2_gz_path, fastq_compressor)?;
        write_isoform_truth(&state.circs, &state.prefix)?;

        let sample_total_read_pairs = state.next_read_index - 1;
        let sample_circ_read_pairs: usize =
            state.circs.iter().map(|circ| circ.read_pair_count).sum();
        total_read_pairs += sample_total_read_pairs;
        circ_read_pairs += sample_circ_read_pairs;
        linear_read_pairs += sample_total_read_pairs.saturating_sub(sample_circ_read_pairs);
        bsj_read_pairs += state
            .circs
            .iter()
            .map(|circ| circ.bsj_read_pair_count)
            .sum::<usize>();
        bsj_reads += state
            .circs
            .iter()
            .map(|circ| circ.bsj_read_count)
            .sum::<usize>();
        sample_circs.push(state.circs);
    }
    if args.out_prefixes.len() > 1 {
        write_sample_usage_truths(&sample_circs, &usage_profiles)?;
    }

    let isoform_count: usize = circs.iter().map(|circ| circ.isoforms.len()).sum();

    let summary = SimulationSummary {
        sample_count: args.out_prefixes.len(),
        circ_count: circs.len(),
        isoform_count,
        total_read_pairs,
        circ_read_pairs,
        linear_read_pairs,
        bsj_reads,
        bsj_read_pairs,
    };
    // Post-run feedback for the `--bsj-fraction` contract: sampling variance
    // is tiny at benchmark scale, so a large deviation means the planning
    // approximation drifted (for example many multi-isoform loci whose real
    // pairs favor shorter, higher-BSJ-probability isoforms) and the user
    // should see it instead of silently trusting the fixture.
    if let Some(fraction) = args.bsj_fraction {
        if summary.total_read_pairs > 0 {
            let achieved = summary.bsj_read_pairs as f64 / summary.total_read_pairs as f64;
            let deviation = (achieved - fraction).abs() / fraction;
            if deviation > 0.25 {
                log_warn(&format!(
                    "achieved BSJ fraction {:.4} deviates {:.0}% from the --bsj-fraction target {:.4}",
                    achieved,
                    deviation * 100.0,
                    fraction
                ));
            }
        }
    }
    Ok(summary)
}

#[cfg(test)]
mod tests;
