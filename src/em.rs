//! Isoform-level EM quantification over `type=bsj` segment evidence.
//!
//! This module is the development core of the isoform quantification main line
//! (`docs/01` "后续开发主线", design baseline in `docs/07` §12.7): a candidate
//! isoform set is built first (pseudo-all enumeration; this module consumes the
//! already-enumerated `<prefix>.isoforms.gtf` candidates), and each sample's
//! BSJ reads are then assigned to those candidates with a capture-corrected EM.
//! Single-sample quantification is the n=1 instance of the same protocol; the
//! cohort integrator will reuse `em_assign` once its switching gate is retired.
//!
//! Observation model: every BSJ read pair belongs to one candidate isoform's
//! molecule. A pair observed from isoform `i` is compatible with candidate `j`
//! when every splice edge the pair directly observes is present in `j` and no
//! contiguous block of the pair confidently spans over a `j` edge (the same
//! anchor rule as mature classification). The number of BSJ pairs a molecule
//! produces additionally depends on the isoform length through
//! `P(BSJ pair) = min(f, 2×read_len) / L` (`docs/06` §2.2), so the M-step
//! divides expected reads by the per-isoform capture probability before
//! normalizing; skipping this correction systematically underestimates longer
//! isoforms. Identifiability is bounded by evidence: reads whose compatible
//! candidate sets are identical form equivalence classes, and EM keeps the
//! initialization (uniform) inside a class that never receives distinguishing
//! evidence.

use anyhow::{Context, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead, BufWriter, Write};

use crate::ciri_as::{
    major_contiguous_segment_spans, major_segment_junction_chain, major_segment_row,
    major_segments_columns, MajorEdge, MajorJunction, MajorSegmentRow, MajorSegmentsColumns,
    MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH,
};

/// Fragment-span model shared with the simulator's sampling code.
///
/// The EM capture probability must integrate over the same insert distribution
/// the reads were generated (and real libraries are) sampled with, so the
/// parameters mirror `ciri-simulator`'s CLI defaults.
#[derive(Debug, Clone, Copy)]
pub struct InsertModelParams {
    /// Paired-end read length.
    pub read_len: usize,
    /// Mean primary fragment span.
    pub insert_len: f64,
    /// Primary fragment span standard deviation.
    pub insert_sd: f64,
    /// Mean minor long-fragment span.
    pub insert_len_minor: f64,
    /// Minor long-fragment span standard deviation.
    pub insert_sd_minor: f64,
    /// Fraction of fragments drawn from the minor distribution.
    pub minor_insert_fraction: f64,
}

impl Default for InsertModelParams {
    fn default() -> Self {
        Self {
            read_len: 150,
            insert_len: 260.0,
            insert_sd: 40.0,
            insert_len_minor: 420.0,
            insert_sd_minor: 60.0,
            minor_insert_fraction: 0.10,
        }
    }
}

impl InsertModelParams {
    /// Extracts the fragment model from simulator CLI arguments so the
    /// simulator's calibration and the EM capture model cannot drift apart.
    pub fn from_simulator(
        read_len: usize,
        insert_len: usize,
        insert_sd: f64,
        insert_len_minor: usize,
        insert_sd_minor: f64,
        minor_insert_fraction: f64,
    ) -> Self {
        Self {
            read_len,
            insert_len: insert_len as f64,
            insert_sd,
            insert_len_minor: insert_len_minor as f64,
            insert_sd_minor,
            minor_insert_fraction,
        }
    }
}

const EM_GRID_POINTS: usize = 257;
const EM_GRID_HALF_WIDTH: f64 = 4.0;

/// Evaluates `E[min(round(max(f, lower)) clamped, cap)]` for one normal insert
/// component on a deterministic symmetric grid with Gaussian point weights.
///
/// Equal-weight z grids approximate a uniform, not normal, distribution, so
/// each point carries the standard-normal density weight renormalized over the
/// ±4σ window; the discarded tail mass (~6e-5) is negligible and the
/// renormalization keeps the mean exact. Kept in lockstep with the simulator's
/// sampling path (`sample_insert_len` applies `round` then the `lower` floor).
pub fn expected_min_insert_component(
    _params: &InsertModelParams,
    mean: f64,
    sd: f64,
    lower: f64,
    upper: f64,
    cap: f64,
) -> f64 {
    if sd <= 0.0 {
        let f = mean.max(lower).min(upper).round();
        return f.min(cap);
    }
    let mut acc = 0.0f64;
    let mut weight_total = 0.0f64;
    for i in 0..EM_GRID_POINTS {
        let z = -EM_GRID_HALF_WIDTH
            + (2.0 * EM_GRID_HALF_WIDTH) * (i as f64) / ((EM_GRID_POINTS - 1) as f64);
        let weight = (-0.5 * z * z).exp();
        weight_total += weight;
        let f = (mean + sd * z).max(lower).min(upper).round();
        acc += weight * f.min(cap);
    }
    acc / weight_total
}

/// Evaluates `E[min(f, cap)]` over the ordinary major/minor insert mixture.
pub fn expected_min_insert_mixture(params: &InsertModelParams, cap: f64) -> f64 {
    let minor = params.minor_insert_fraction;
    let major_weight = (1.0 - minor).max(0.0);
    let lower = params.read_len as f64;
    major_weight
        * expected_min_insert_component(
            params,
            params.insert_len,
            params.insert_sd,
            lower,
            f64::INFINITY,
            cap,
        )
        + minor
            * expected_min_insert_component(
                params,
                params.insert_len_minor,
                params.insert_sd_minor,
                lower,
                f64::INFINITY,
                cap,
            )
}

/// Estimates the per-pair BSJ capture probability for one isoform length.
///
/// A pair is BSJ when either mate's read window wraps the circular transcript
/// boundary; for insert length `f` this probability is exactly
/// `min(f, 2×read_len) / L` (the geometric rule validated against simulator
/// truth in `docs/06` §2.2). The expectation integrates the short-circ
/// full-length bias branch too so EM and the simulator's `--bsj-fraction`
/// calibration share one capture model.
pub fn bsj_pair_probability(iso_len: usize, params: &InsertModelParams) -> f64 {
    if iso_len == 0 {
        return 0.0;
    }
    let l = iso_len as f64;
    let cap = (params.read_len as f64) * 2.0;
    let ordinary = expected_min_insert_mixture(params, cap);
    // Short-circ full-length bias mirrors the simulator constants
    // (SHORT_CIRC_FULL_LENGTH_MAX_LEN = 300, BIAS_FRACTION = 0.70).
    let e_min = if l <= 300.0 {
        let fl_sd = (l * 0.06).max(8.0);
        let fl_lower = params.read_len as f64;
        let fl_upper = (l + params.read_len as f64 / 3.0).max(params.read_len as f64);
        0.70 * expected_min_insert_component(params, l, fl_sd, fl_lower, fl_upper, cap)
            + 0.30 * ordinary
    } else {
        ordinary
    };
    (e_min / l).min(1.0)
}

/// One candidate isoform participating in EM.
#[derive(Debug, Clone)]
pub(crate) struct EmCandidate {
    /// Isoform identifier as written in `<prefix>.isoforms.gtf`.
    #[allow(dead_code)]
    pub isoform_id: String,
    /// Internal splice edges (consecutive-exon junctions), genomic ascending.
    pub edges: BTreeSet<MajorEdge>,
    /// Molecule length in bases (sum of exon lengths).
    pub length: i32,
}

/// One BSJ read pair's structure evidence (both mates merged).
#[derive(Debug, Clone)]
pub(crate) struct EmObservation {
    /// Splice edges directly observed by either mate.
    pub edges: BTreeSet<MajorEdge>,
    /// Contiguous aligned blocks (both mates), used for exclusion tests.
    pub spans: Vec<(i32, i32)>,
}

/// Exclusion anchor: a contiguous block must cover at least this many bases on
/// both sides of a candidate intron before it counts as contradicting evidence.
pub const EM_EXCLUSION_ANCHOR: i32 = MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH;

/// Scores binary compatibility between one observation and one candidate.
///
/// Identical to the cohort assignment rule: all observed edges must be present
/// in the candidate and no observation span may exclude a candidate edge.
fn observation_compatible(observation: &EmObservation, candidate: &EmCandidate) -> bool {
    if !observation
        .edges
        .iter()
        .all(|edge| candidate.edges.contains(edge))
    {
        return false;
    }
    candidate.edges.iter().all(|edge| {
        !observation.spans.iter().any(|&(span_start, span_end)| {
            let left_anchor_start = edge.donor_end - EM_EXCLUSION_ANCHOR + 1;
            let right_anchor_end = edge.acceptor_start + EM_EXCLUSION_ANCHOR - 1;
            span_start <= left_anchor_start && span_end >= right_anchor_end
        })
    })
}

/// EM assignment result for one circRNA locus.
#[derive(Debug, Clone)]
pub struct EmLocusResult {
    /// Isoform id per entry, mirroring the input candidate order.
    pub isoform_ids: Vec<String>,
    /// Molecule-fraction usage per candidate (sums to 1 when any read
    /// assignment happened; all zeros when the locus had no usable reads).
    pub usage: Vec<f64>,
    /// Expected BSJ read pairs per candidate (the raw EM responsibility sum).
    pub expected_reads: Vec<f64>,
    /// Total BSJ observations consumed for this locus.
    pub observations: usize,
    /// Observations compatible with no candidate (evidence inconsistent).
    pub unassigned: usize,
    /// Number of distinct compatibility classes.
    pub classes: usize,
    /// Compatibility-class debug detail (compatible candidate ids, count),
    /// only populated when the caller requests it via `with_class_debug`.
    pub class_detail: Vec<(Vec<String>, u64)>,
}

/// Runs the capture-corrected EM for one locus.
///
/// Reads are grouped into compatibility classes first (identical candidate
/// bitsets), so per-class responsibilities are computed once. The iteration
/// alternates class-level E-steps with a capture-corrected M-step
/// (`θ_i ∝ Σ_r w_ri / p_i`) and stops after `max_iter` rounds or when the
/// largest usage update drops below `tol`.
pub(crate) fn em_assign(
    isoform_ids: &[String],
    candidates: &[EmCandidate],
    observations: &[EmObservation],
    params: &InsertModelParams,
    max_iter: usize,
    tol: f64,
) -> EmLocusResult {
    em_assign_with_debug(
        isoform_ids,
        candidates,
        observations,
        params,
        max_iter,
        tol,
        false,
    )
}

/// Same as [`em_assign`] with an optional compatibility-class dump for
/// development diagnostics.
pub(crate) fn em_assign_with_debug(
    isoform_ids: &[String],
    candidates: &[EmCandidate],
    observations: &[EmObservation],
    params: &InsertModelParams,
    max_iter: usize,
    tol: f64,
    with_class_debug: bool,
) -> EmLocusResult {
    let n = candidates.len();
    let capture: Vec<f64> = candidates
        .iter()
        .map(|c| bsj_pair_probability(c.length.max(0) as usize, params))
        .collect();
    // Compatibility classes: identical candidate bitsets share one E-step.
    let mut classes: BTreeMap<Vec<usize>, u64> = BTreeMap::new();
    let mut unassigned = 0usize;
    for observation in observations {
        let compatible: Vec<usize> = (0..n)
            .filter(|&i| observation_compatible(observation, &candidates[i]))
            .collect();
        if compatible.is_empty() {
            unassigned += 1;
            continue;
        }
        *classes.entry(compatible).or_insert(0) += 1;
    }
    let class_list: Vec<(Vec<usize>, u64)> = classes.into_iter().collect();
    let class_detail = if with_class_debug {
        class_list
            .iter()
            .map(|(compatible, count)| {
                (
                    compatible.iter().map(|&i| isoform_ids[i].clone()).collect(),
                    *count,
                )
            })
            .collect()
    } else {
        Vec::new()
    };

    // Uniform molecule-fraction initialization; equivalence classes without
    // distinguishing evidence keep this prior at the EM fixed point.
    let mut usage = vec![1.0 / n as f64; n];
    let mut expected_reads = vec![0.0f64; n];
    for _ in 0..max_iter {
        expected_reads = vec![0.0f64; n];
        for (compatible, count) in &class_list {
            let denom: f64 = compatible.iter().map(|&i| usage[i] * capture[i]).sum();
            if denom <= 0.0 {
                continue;
            }
            for &i in compatible {
                expected_reads[i] += (*count as f64) * usage[i] * capture[i] / denom;
            }
        }
        let mut next = vec![0.0f64; n];
        for i in 0..n {
            if capture[i] > 0.0 {
                next[i] = expected_reads[i] / capture[i];
            }
        }
        let total: f64 = next.iter().sum();
        if total <= 0.0 {
            // No candidate received any expected read; keep the prior.
            break;
        }
        for value in next.iter_mut() {
            *value /= total;
        }
        let delta = usage
            .iter()
            .zip(&next)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0f64, f64::max);
        usage = next;
        if delta < tol {
            break;
        }
    }
    // Recompute the final responsibilities for reporting (cheap, class-based).
    expected_reads = vec![0.0f64; n];
    for (compatible, count) in &class_list {
        let denom: f64 = compatible.iter().map(|&i| usage[i] * capture[i]).sum();
        if denom <= 0.0 {
            continue;
        }
        for &i in compatible {
            expected_reads[i] += (*count as f64) * usage[i] * capture[i] / denom;
        }
    }
    EmLocusResult {
        isoform_ids: isoform_ids.to_vec(),
        usage,
        expected_reads,
        observations: observations.len(),
        unassigned,
        classes: class_list.len(),
        class_detail,
    }
}

/// One circRNA locus assembled from the isoform GTF (candidates) and the
/// segments file (BSJ read observations).
#[derive(Debug, Clone)]
struct EmLocusInput {
    gene: String,
    chrom: String,
    start: i32,
    end: i32,
    strand: char,
    isoform_ids: Vec<String>,
    candidates: Vec<EmCandidate>,
    observations: Vec<EmObservation>,
}

fn gtf_attribute(fields: &str, key: &str) -> Option<String> {
    for item in fields.split(';') {
        let trimmed = item.trim();
        // Non-matching items must be skipped, not short-circuit the scan:
        // attribute order places `gene_id` before `transcript_id`.
        let Some(rest) = trimmed.strip_prefix(key) else {
            continue;
        };
        let value = rest.strip_prefix(' ').unwrap_or(rest).strip_prefix('"')?;
        return Some(value.trim_end_matches('"').to_string());
    }
    None
}

fn parse_locus_id(id: &str) -> Option<(String, i32, i32)> {
    let (chrom, span) = id.split_once(':')?;
    let (start, end) = span.split_once('|')?;
    Some((chrom.to_string(), start.parse().ok()?, end.parse().ok()?))
}

/// Reads `<prefix>.isoforms.gtf` and groups candidate exon chains per locus.
///
/// Candidates are keyed by the circRNA-row coordinates, which is also the join
/// key for the `circ_id` column (`chr:start|end`) in the segments file.
fn load_em_candidates(gtf_path: &str) -> Result<BTreeMap<(String, i32, i32), EmLocusInput>> {
    let mut loci: BTreeMap<(String, i32, i32), EmLocusInput> = BTreeMap::new();
    let mut chains: BTreeMap<String, Vec<(String, Vec<(i32, i32)>)>> = BTreeMap::new();
    for line in std::fs::read_to_string(gtf_path)?.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            continue;
        }
        let attrs = fields[8];
        let Some(gene) = gtf_attribute(attrs, "gene_id") else {
            continue;
        };
        match fields[2] {
            "circRNA" => {
                let key = (
                    fields[0].to_string(),
                    fields[3].parse()?,
                    fields[4].parse()?,
                );
                loci.entry(key).or_insert_with(|| EmLocusInput {
                    gene: gene.clone(),
                    chrom: fields[0].to_string(),
                    start: fields[3].parse().unwrap_or(0),
                    end: fields[4].parse().unwrap_or(0),
                    strand: fields[6].chars().next().unwrap_or('+'),
                    isoform_ids: Vec::new(),
                    candidates: Vec::new(),
                    observations: Vec::new(),
                });
            }
            "exon" => {
                let transcript = gtf_attribute(attrs, "transcript_id")
                    .with_context(|| format!("exon row without transcript_id: {line}"))?;
                let per_gene = chains.entry(gene).or_default();
                match per_gene.iter_mut().find(|(tid, _)| *tid == transcript) {
                    Some((_, exons)) => exons.push((fields[3].parse()?, fields[4].parse()?)),
                    None => {
                        per_gene.push((transcript, vec![(fields[3].parse()?, fields[4].parse()?)]))
                    }
                }
            }
            _ => {}
        }
    }
    // Attach chains to loci through the stored gene id.
    let keys_by_gene: BTreeMap<String, (String, i32, i32)> = loci
        .iter()
        .map(|(key, locus)| (locus.gene.as_str(), key.clone()))
        .map(|(gene, key)| (gene.to_string(), key))
        .collect();
    for (gene, transcripts) in chains {
        let Some(key) = keys_by_gene.get(gene.as_str()) else {
            continue;
        };
        let locus = loci.get_mut(key).expect("locus registered");
        for (transcript, mut exons) in transcripts {
            exons.sort();
            let mut edges = BTreeSet::new();
            for pair in exons.windows(2) {
                if pair[0].1 < pair[1].0 {
                    edges.insert(MajorEdge {
                        donor_end: pair[0].1,
                        acceptor_start: pair[1].0,
                        strand: locus.strand,
                    });
                }
            }
            let length: i32 = exons.iter().map(|(s, e)| e - s + 1).sum();
            locus.isoform_ids.push(transcript.clone());
            locus.candidates.push(EmCandidate {
                isoform_id: transcript,
                edges,
                length,
            });
        }
    }
    Ok(loci)
}

/// Parses one segments row into EM observation evidence for a locus.
///
/// The geometry helpers take a `CircRecord` for locus bounds; EM only consumes
/// the span coordinates, so the remaining record fields are placeholders.
fn observation_from_row(row: &MajorSegmentRow, locus: &EmLocusInput) -> EmObservation {
    let circ = crate::ciri_as::CircRecord {
        id: locus_key(&locus.chrom, locus.start, locus.end),
        chr: locus.chrom.clone(),
        start: locus.start,
        end: locus.end,
        junction_read_count: String::new(),
        gene_id: locus.gene.clone(),
        strand: locus.strand.to_string(),
    };
    let mut edges = BTreeSet::new();
    for segments in [row.r1_segments, row.r2_segments] {
        for junction in major_segment_junction_chain(segments, &circ) {
            if let MajorJunction::Edge(edge) = junction {
                edges.insert(edge);
            }
        }
    }
    let mut spans = Vec::new();
    for segments in [row.r1_segments, row.r2_segments] {
        spans.extend(major_contiguous_segment_spans(segments, &circ));
    }
    EmObservation { edges, spans }
}

fn locus_key(chrom: &str, start: i32, end: i32) -> String {
    format!("{chrom}:{start}|{end}")
}

/// Quantifies one completed single-sample run: reads `<prefix>.isoforms.gtf`
/// candidates plus `<prefix>.segments` BSJ observations, runs the EM per
/// locus, and writes `<prefix>.em_usage.tsv`.
///
/// This is the development entry of the quantification main line; it is
/// intentionally a sidecar so the parity-locked `.out/.bsj/.segments/.isoforms`
/// contracts stay untouched.
pub fn em_quantify_prefix(
    prefix: &str,
    params: &InsertModelParams,
    max_iter: usize,
    tol: f64,
) -> Result<EmLocusResultSummary> {
    let gtf_path = format!("{prefix}.isoforms.gtf");
    let segments_path = format!("{prefix}.segments");
    let mut loci = load_em_candidates(&gtf_path)?;
    let segments_file = std::fs::File::open(&segments_path)
        .with_context(|| format!("open segments {segments_path}"))?;
    let mut lines = std::io::BufReader::new(segments_file).lines();
    let header = lines
        .next()
        .transpose()?
        .ok_or_else(|| anyhow::anyhow!("empty segments file: {segments_path}"))?;
    let columns: MajorSegmentsColumns = major_segments_columns(&header, &segments_path)?;
    for line in lines {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let Some(row) = major_segment_row(&cols, columns) else {
            continue;
        };
        if row.type_name != "bsj" {
            continue;
        }
        let Some((chrom, start, end)) = parse_locus_id(row.circ_id) else {
            continue;
        };
        let Some(locus) = loci.get_mut(&(chrom, start, end)) else {
            continue;
        };
        locus.observations.push(observation_from_row(&row, locus));
    }

    let debug_path = format!("{prefix}.em_debug.tsv");
    let mut debug =
        std::fs::File::create(&debug_path).with_context(|| format!("create {debug_path}"))?;
    writeln!(debug, "circRNA_id\tisoform_ids\tclass_compatible\tcount")?;

    // Dev-entry output stays a sidecar (`<prefix>.em_usage.tsv`): the main
    // flow writes `<prefix>.isoforms.usage.tsv` itself, so the harness must
    // never overwrite the user-facing file.
    let out_path = format!("{prefix}.em_usage.tsv");
    let writer = std::fs::File::create(&out_path).with_context(|| format!("create {out_path}"))?;
    let mut writer = BufWriter::new(writer);
    writeln!(writer, "circRNA_id\tisoform_id\tusage")?;
    let mut loci_quantified = 0usize;
    let mut multi_iso_loci = 0usize;
    let mut na_loci = 0usize;
    for (_key, locus) in &mut loci {
        if locus.candidates.is_empty() {
            continue;
        }
        // NA-skip parity with the cohort path (user decision, 2026-11-26): a
        // locus without BSJ observations has no read evidence, so it is not
        // quantified against the uniform prior. Single-sample loci should
        // never hit this branch; the count surfaces the anomaly.
        if locus.observations.is_empty() {
            na_loci += 1;
            continue;
        }
        let result = crate::em::em_assign_with_debug(
            &locus.isoform_ids,
            &locus.candidates,
            &locus.observations,
            params,
            max_iter,
            tol,
            true,
        );
        if locus.candidates.len() > 1 {
            multi_iso_loci += 1;
        }
        loci_quantified += 1;
        let circ_id = locus_key(&locus.chrom, locus.start, locus.end);
        for (idx, isoform_id) in result.isoform_ids.iter().enumerate() {
            // Skip zero-usage candidates: they have no BSJ read evidence and
            // would confuse downstream analysis (only candidates with actual
            // read support belong in the output).
            if result.expected_reads[idx] <= 0.0 {
                continue;
            }
            writeln!(writer, "{circ_id}\t{isoform_id}\t{:.4}", result.usage[idx])?;
        }
        for (compatible, count) in &result.class_detail {
            writeln!(
                debug,
                "{circ_id}\t{}\t{}\t{}",
                compatible.join(","),
                compatible.len(),
                count
            )?;
        }
    }
    writer.flush()?;
    Ok(EmLocusResultSummary {
        out_path,
        loci_quantified,
        multi_iso_loci,
        em_na_loci: na_loci,
    })
}

/// Run summary returned by [`em_quantify_prefix`].
#[derive(Debug, Clone)]
pub struct EmLocusResultSummary {
    /// Sidecar path written.
    pub out_path: String,
    /// Loci quantified (with at least one candidate).
    pub loci_quantified: usize,
    /// Loci with more than one candidate.
    pub multi_iso_loci: usize,
    /// Loci skipped for having no BSJ observations (NA-skip contract);
    /// theoretically zero for a healthy single-sample run.
    pub em_na_loci: usize,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn edge(donor_end: i32, acceptor_start: i32) -> MajorEdge {
        MajorEdge {
            donor_end,
            acceptor_start,
            strand: '+',
        }
    }

    fn candidate(isoform_id: &str, length: i32, edges: &[MajorEdge]) -> EmCandidate {
        EmCandidate {
            isoform_id: isoform_id.to_string(),
            edges: edges.iter().copied().collect(),
            length,
        }
    }

    #[test]
    fn capture_probability_decreases_with_length_and_saturates() {
        let params = InsertModelParams::default();
        let short = bsj_pair_probability(300, &params);
        let long = bsj_pair_probability(3000, &params);
        let tiny = bsj_pair_probability(150, &params);
        assert!((tiny - 1.0).abs() < 1e-9, "short isoforms saturate at 1.0");
        assert!(short > long, "longer isoforms capture fewer BSJ pairs");
        assert!(long > 0.0 && long < 1.0);
    }

    #[test]
    fn em_recovers_truth_usage_with_capture_correction() {
        // Two candidates with identical lengths except a 3x difference; reads
        // carry candidate-private edges so every read identifies its isoform.
        let params = InsertModelParams::default();
        let e1 = edge(100, 900);
        let e2 = edge(100, 500);
        let candidates = vec![
            candidate("iso1", 1500, &[e1]),
            candidate("iso2", 500, &[e2]),
        ];
        let mut observations = Vec::new();
        // 0.8 / 0.2 molecule truth. Observed BSJ read counts are molecules
        // scaled by each isoform's capture probability, so the raw counts are
        // length-biased and the uncorrected assignment would be wrong.
        let p1 = bsj_pair_probability(1500, &params);
        let p2 = bsj_pair_probability(500, &params);
        let n1 = (800.0 * p1).round() as usize;
        let n2 = (200.0 * p2).round() as usize;
        assert!(
            n1.abs_diff(n2) > 10,
            "length bias must be visible: {n1} vs {n2}"
        );
        for _ in 0..n1 {
            observations.push(EmObservation {
                edges: BTreeSet::from([e1]),
                spans: Vec::new(),
            });
        }
        for _ in 0..n2 {
            observations.push(EmObservation {
                edges: BTreeSet::from([e2]),
                spans: Vec::new(),
            });
        }
        let result = em_assign(
            &["iso1".to_string(), "iso2".to_string()],
            &candidates,
            &observations,
            &params,
            200,
            1e-9,
        );
        // With distinguishing evidence the EM converges to the molecule
        // fractions 0.8 / 0.2 regardless of the capture-rate difference.
        // The residual ~4e-4 is integer count rounding of the scaled reads.
        assert!((result.usage[0] - 0.8).abs() < 0.005, "{:?}", result.usage);
        assert!((result.usage[1] - 0.2).abs() < 0.005, "{:?}", result.usage);
    }

    #[test]
    fn em_keeps_prior_inside_undistinguishable_classes() {
        // Both reads are compatible with both candidates (no observed edges);
        // the equivalence class has no distinguishing evidence, so EM must
        // hold the uniform initialization instead of inventing a split.
        let params = InsertModelParams::default();
        let candidates = vec![
            candidate("iso1", 1000, &[edge(100, 900)]),
            candidate("iso2", 2000, &[edge(100, 1900)]),
        ];
        let observations = vec![
            EmObservation {
                edges: BTreeSet::new(),
                spans: Vec::new()
            };
            50
        ];
        let result = em_assign(
            &["iso1".to_string(), "iso2".to_string()],
            &candidates,
            &observations,
            &params,
            200,
            1e-9,
        );
        assert!((result.usage[0] - 0.5).abs() < 1e-9, "{:?}", result.usage);
        assert_eq!(result.classes, 1);
    }

    #[test]
    fn exclusion_span_veto_and_missing_edge_are_incompatible() {
        let shared = edge(100, 900);
        let candidate = candidate("iso1", 1000, &[shared]);
        let missing = EmObservation {
            edges: BTreeSet::from([edge(100, 500)]),
            spans: Vec::new(),
        };
        let vetoed = EmObservation {
            edges: BTreeSet::new(),
            spans: vec![(50, 950)],
        };
        assert!(!observation_compatible(&missing, &candidate));
        assert!(!observation_compatible(&vetoed, &candidate));
        let compatible = EmObservation {
            edges: BTreeSet::from([shared]),
            spans: vec![(0, 120)],
        };
        assert!(observation_compatible(&compatible, &candidate));
    }
}
