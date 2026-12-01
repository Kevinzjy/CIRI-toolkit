//! Isoform-level EM quantification over `type=bsj` segment evidence.
//!
//! This module is the EM math core of the isoform quantification main line
//! (`docs/01` "后续开发主线", design baseline in `docs/07` §12.7): callers (the
//! single-sample isoform stage and `ciri-assemble`) build the pseudo-all
//! candidate set and BSJ observations in memory and hand them to `em_assign`,
//! which performs the capture-corrected assignment. The former on-disk
//! re-parse harness (`examples/em_dev.rs` + `em_quantify_prefix`) was removed
//! on 2026-11-29: EM is fast enough that parameter tuning simply re-runs the
//! main flow instead of maintaining a second parsing path.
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

use std::collections::{BTreeMap, BTreeSet};

use crate::ciri_as::{MajorEdge, MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH};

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
    /// Number of raw BSJ reads collapsed into this exact pattern during
    /// ingest. Dedup is exact, not approximate: compatibility is invariant
    /// to span order (`observation_compatible` only runs any/all checks) and
    /// the EM consumes only integer compatibility-class counts, so a
    /// collapsed pattern with multiplicity `count` contributes exactly the
    /// same class totals as `count` separate one-read observations.
    pub count: u64,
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
    let n = candidates.len();
    let capture: Vec<f64> = candidates
        .iter()
        .map(|c| bsj_pair_probability(c.length.max(0) as usize, params))
        .collect();
    // Compatibility classes: identical candidate bitsets share one E-step.
    // `count` carries the ingest-side pattern multiplicity (batch-1 memory
    // work): class totals are integer sums, so collapsed BSJ patterns keep
    // byte-identical EM results while the compatibility pass runs once per
    // unique pattern instead of once per read.
    let mut classes: BTreeMap<Vec<usize>, u64> = BTreeMap::new();
    let mut unassigned = 0usize;
    let mut raw_observations = 0usize;
    for observation in observations {
        raw_observations += observation.count as usize;
        let compatible: Vec<usize> = (0..n)
            .filter(|&i| observation_compatible(observation, &candidates[i]))
            .collect();
        if compatible.is_empty() {
            unassigned += observation.count as usize;
            continue;
        }
        *classes.entry(compatible).or_insert(0) += observation.count;
    }
    let class_list: Vec<(Vec<usize>, u64)> = classes.into_iter().collect();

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
        observations: raw_observations,
        unassigned,
        classes: class_list.len(),
    }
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
                count: 1,
            });
        }
        for _ in 0..n2 {
            observations.push(EmObservation {
                edges: BTreeSet::from([e2]),
                spans: Vec::new(),
                count: 1,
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
                spans: Vec::new(),
                count: 1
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
            count: 1,
        };
        let vetoed = EmObservation {
            edges: BTreeSet::new(),
            spans: vec![(50, 950)],
            count: 1,
        };
        assert!(!observation_compatible(&missing, &candidate));
        assert!(!observation_compatible(&vetoed, &candidate));
        let compatible = EmObservation {
            edges: BTreeSet::from([shared]),
            spans: vec![(0, 120)],
            count: 1,
        };
        assert!(observation_compatible(&compatible, &candidate));
    }
}
