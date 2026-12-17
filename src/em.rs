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
    /// to span order (`observation_compatible_reference` only runs any/all
    /// checks) and
    /// the EM consumes only integer compatibility-class counts, so a
    /// collapsed pattern with multiplicity `count` contributes exactly the
    /// same class totals as `count` separate one-read observations.
    pub count: u64,
}

/// Exclusion anchor: a contiguous block must cover at least this many bases on
/// both sides of a candidate intron before it counts as contradicting evidence.
pub const EM_EXCLUSION_ANCHOR: i32 = MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH;

/// Canonical reference predicate for binary compatibility between one
/// observation and one candidate.
///
/// Identical to the cohort assignment rule: all observed edges must be present
/// in the candidate and no observation span may exclude a candidate edge.
/// Canonical reference predicate, kept only for property-test comparison:
/// the production compatibility pass is now the locus-level bitmask
/// implementation in `compatibility_classes`; this function is the sole
/// behavioral baseline (`#[cfg(test)]`, not compiled in normal builds).
#[cfg(test)]
fn observation_compatible_reference(observation: &EmObservation, candidate: &EmCandidate) -> bool {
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

/// Locus-level compatibility pre-pass result consumed by `em_assign`.
///
/// In non-test builds the cohort loop consumes only `classes` (F1b memoization
/// key) and passes zeros for the counters into [`em_assign_classes`]; the
/// counters are read by the test-only `em_assign` wrapper and the property
/// tests, so the fields stay `pub(crate)` with a targeted `allow`.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) struct CompatibilityPass {
    /// Compatibility class -> summed ingest multiplicity, keyed by the
    /// ascending candidate-index vector. `BTreeMap` keeps the same
    /// lexicographic class order (and therefore the same EM iteration order)
    /// as the pre-bitmask implementation.
    pub(crate) classes: BTreeMap<Vec<usize>, u64>,
    /// Reads whose observation pattern is compatible with no candidate.
    pub(crate) unassigned: usize,
    /// Total ingested BSJ reads for the locus (assigned + unassigned).
    pub(crate) raw_observations: usize,
}

/// Builds the EM compatibility classes for one locus with a locus-level
/// bitmask pre-pass (Step 2-C, 2026-12-15).
///
/// Replaces the per-observation × per-candidate reference scan that dominated
/// the 5086-sample cluster phase-3 stragglers: every (observation, candidate)
/// pair re-iterated the candidate's `BTreeSet<MajorEdge>` (12-byte keys,
/// pointer chasing) and linearly scanned `spans`, ≈1e7 pairs × ~2.5 µs ≈ 25 s
/// on dense loci (`docs/03` "C EM 兼容性 pass 位掩码化"). The new cost is a
/// one-time universe/mask construction plus a constant number of 64-bit word
/// operations per (observation, candidate) pair.
///
/// Construction:
/// 1. `universe` is the union of all candidate edges in `BTreeSet<MajorEdge>`
///    order (`Ord` on `donor_end`, `acceptor_start`, `strand`); positions are
///    resolved with `binary_search_by` because the universe is sorted — no
///    hash map is introduced so `MajorEdge` ordering stays the single key.
/// 2. `cand_masks[i][w]` bit `p` marks that candidate `i` contains
///    `universe[64*w + p]`; `words = (E + 63) / 64`.
/// 3. Per observation, `obs_mask` marks its edges and `excl_mask` marks every
///    universe edge whose anchor interval
///    `[donor_end - anchor + 1, acceptor_start + anchor - 1]` is fully
///    covered by some span. The coverage expression is preserved verbatim
///    (same `i32` arithmetic as the reference predicate; no rewritten
///    `span + 9 <= donor_end` form) so overflow semantics cannot drift. Both
///    scratch masks are allocated once per locus and reused with `fill(0)`.
///
/// Equivalence to the reference predicate (byte-identical `em_assign` input):
/// - (i) "every observed edge is present in the candidate" ⇔
///   `(obs_mask & !cand_mask) == 0`. An observation edge outside the universe
///   is absent from every candidate, so it short-circuits to `unassigned`
///   before any mask compare — exactly the old
///   `obs.edges.all(|e| candidate.edges.contains(e))` fail-for-every-candidate
///   behavior.
/// - (ii) "no candidate edge is covered by any observation span" ⇔
///   `(excl_mask & cand_mask) == 0`: `excl_mask` covers all universe edges,
///   a superset of any candidate's edge set, so the intersection is empty
///   precisely when no candidate edge is covered.
/// - (iii) candidates are scanned in ascending index order `(0..n)`, so each
///   class key `Vec<usize>` equals the old `(0..n).filter(...)` vector and
///   `BTreeMap` iteration feeds `em_assign` the identical EM-loop input.
pub(crate) fn compatibility_classes(
    candidates: &[EmCandidate],
    observations: &[EmObservation],
) -> CompatibilityPass {
    let n = candidates.len();
    let mut classes: BTreeMap<Vec<usize>, u64> = BTreeMap::new();
    let mut unassigned = 0usize;
    let mut raw_observations = 0usize;
    if n == 0 {
        // No candidates: the old `(0..n).filter` produced an empty compatible
        // list for every observation, i.e. every read is unassigned.
        raw_observations = observations
            .iter()
            .map(|observation| observation.count as usize)
            .sum();
        unassigned = raw_observations;
        return CompatibilityPass {
            classes,
            unassigned,
            raw_observations,
        };
    }

    // Locus-wide edge universe (union of candidate edges, `BTreeSet` order).
    let mut universe_set: BTreeSet<MajorEdge> = BTreeSet::new();
    for candidate in candidates {
        universe_set.extend(candidate.edges.iter().copied());
    }
    let universe: Vec<MajorEdge> = universe_set.into_iter().collect();
    let words = universe.len().div_ceil(64);

    // One bitmask per candidate: bit `p` set iff `universe[p]` is an edge of
    // that candidate. Universe membership is guaranteed for candidate edges
    // (the universe is their union), hence the `expect`.
    let cand_masks: Vec<Vec<u64>> = candidates
        .iter()
        .map(|candidate| {
            let mut mask = vec![0u64; words];
            for edge in &candidate.edges {
                let pos = universe
                    .binary_search_by(|probe| probe.cmp(edge))
                    .expect("candidate edge must exist in the locus universe");
                mask[pos / 64] |= 1u64 << (pos % 64);
            }
            mask
        })
        .collect();

    // Scratch masks reused across observations (`fill(0)`) so hot loci do not
    // churn a heap allocation per read pattern.
    let mut obs_mask = vec![0u64; words];
    let mut excl_mask = vec![0u64; words];
    for observation in observations {
        raw_observations += observation.count as usize;
        obs_mask.fill(0);
        excl_mask.fill(0);

        // Observed edges -> bits. An edge outside the universe is absent from
        // every candidate: incompatible with all of them (old all-contains
        // semantics), so the whole read count goes to `unassigned`.
        let mut outside_universe = false;
        for edge in &observation.edges {
            match universe.binary_search_by(|probe| probe.cmp(edge)) {
                Ok(pos) => obs_mask[pos / 64] |= 1u64 << (pos % 64),
                Err(_) => {
                    outside_universe = true;
                    break;
                }
            }
        }
        if outside_universe {
            unassigned += observation.count as usize;
            continue;
        }

        // Exclusion mask: keep the anchor expression byte-identical to the
        // reference predicate. Full universe iteration is intentional — spans
        // are few and locus-sized, so per-edge binary search buys nothing.
        for (pos, edge) in universe.iter().enumerate() {
            let left_anchor_start = edge.donor_end - EM_EXCLUSION_ANCHOR + 1;
            let right_anchor_end = edge.acceptor_start + EM_EXCLUSION_ANCHOR - 1;
            let covered = observation.spans.iter().any(|&(span_start, span_end)| {
                span_start <= left_anchor_start && span_end >= right_anchor_end
            });
            if covered {
                excl_mask[pos / 64] |= 1u64 << (pos % 64);
            }
        }

        // Ascending candidate scan keeps the class key identical to the old
        // `(0..n).filter(observation_compatible)` vector.
        let compatible: Vec<usize> = (0..n)
            .filter(|&i| {
                let cand_mask = &cand_masks[i];
                (0..words).all(|w| {
                    (obs_mask[w] & !cand_mask[w]) == 0 && (excl_mask[w] & cand_mask[w]) == 0
                })
            })
            .collect();
        if compatible.is_empty() {
            unassigned += observation.count as usize;
        } else {
            // Keep the legacy allocation strategy: one fresh `Vec` per
            // observation, moved into the map entry (no buffer reuse).
            *classes.entry(compatible).or_insert(0) += observation.count;
        }
    }
    CompatibilityPass {
        classes,
        unassigned,
        raw_observations,
    }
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
///
/// F1b: production callers now enter through
/// `compatibility_classes` + [`em_assign_classes`] (the cohort loop memoizes
/// by class key and hoists capture). This wrapper stays as the canonical
/// whole-slice entry point for the module's unit and property tests, so the
/// tests keep exercising the exact end-to-end pairing the pre-split code ran.
#[cfg(test)]
pub(crate) fn em_assign(
    isoform_ids: &[String],
    candidates: &[EmCandidate],
    observations: &[EmObservation],
    params: &InsertModelParams,
    max_iter: usize,
    tol: f64,
) -> EmLocusResult {
    let capture: Vec<f64> = candidates
        .iter()
        .map(|c| bsj_pair_probability(c.length.max(0) as usize, params))
        .collect();
    let CompatibilityPass {
        classes,
        unassigned,
        raw_observations,
    } = compatibility_classes(candidates, observations);

    em_assign_classes(
        isoform_ids,
        candidates,
        &capture,
        &classes,
        unassigned,
        raw_observations,
        max_iter,
        tol,
    )
}

/// Runs the capture-corrected EM from a prebuilt compatibility-class input.
///
/// F1b split (2026-12-16, docs/03 "F1 单 locus straggler 算法修复"): the EM
/// iteration is a pure function of `(candidates, capture, class map,
/// max_iter, tol)`; `unassigned` / `raw_observations` only fill the result
/// metadata and never feed the iteration. Callers that already ran
/// `compatibility_classes` (the cohort loop memoizes samples by identical
/// class keys, and capture only depends on `(length, params)` — the same for
/// every sample of a locus) reuse one EM result across identical inputs
/// instead of re-running the ≤200-round loop ≈4000 times per dense locus.
/// The loop body below is moved verbatim from the former `em_assign`, so the
/// two entry points stay bit-identical (property-tested in this module).
pub(crate) fn em_assign_classes(
    isoform_ids: &[String],
    candidates: &[EmCandidate],
    capture: &[f64],
    classes: &BTreeMap<Vec<usize>, u64>,
    unassigned: usize,
    raw_observations: usize,
    max_iter: usize,
    tol: f64,
) -> EmLocusResult {
    let n = candidates.len();
    // Snapshot the class map into the legacy iteration order (`BTreeMap`
    // ascending keys). Cloning keeps the loop body identical to the
    // pre-split `em_assign`; class counts per locus are tiny (1-4 at the
    // 5086-sample slow loci), so the copy cost is negligible next to the
    // EM rounds it enables skipping.
    let class_list: Vec<(Vec<usize>, u64)> = classes
        .iter()
        .map(|(compatible, count)| (compatible.clone(), *count))
        .collect();

    // Uniform molecule-fraction initialization; equivalence classes without
    // distinguishing evidence keep this prior at the EM fixed point. With no
    // compatibility class at all, however, the prior is unassigned mass and
    // must not leak as nonzero usage downstream.
    let mut usage = if class_list.is_empty() {
        vec![0.0; n]
    } else {
        vec![1.0 / n as f64; n]
    };
    // Declared without an initializer: every read is preceded by an
    // unconditional `vec![0.0; n]` fill (loop head or the post-loop
    // recomputation), so a starter value would only ever be overwritten.
    let mut expected_reads: Vec<f64>;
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
    // Capture probabilities can be zero for pathological candidate lengths,
    // making every responsibility denominator zero even when observations
    // have compatible structures. Zeroing here preserves the documented
    // contract (`usage` nonzero only when a read was assigned) while leaving
    // loci with at least one positive expected read unchanged.
    if expected_reads.iter().all(|&expected| expected <= 0.0) {
        usage.fill(0.0);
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

    fn candidate(length: i32, edges: &[MajorEdge]) -> EmCandidate {
        EmCandidate {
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
        let candidates = vec![candidate(1500, &[e1]), candidate(500, &[e2])];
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
            candidate(1000, &[edge(100, 900)]),
            candidate(2000, &[edge(100, 1900)]),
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
    fn empty_observations_report_zero_usage() {
        let params = InsertModelParams::default();
        let candidates = vec![candidate(1000, &[edge(100, 900)])];
        let result = em_assign(&["iso1".to_string()], &candidates, &[], &params, 200, 1e-9);
        assert_eq!(result.usage, vec![0.0]);
        assert_eq!(result.expected_reads, vec![0.0]);
        assert_eq!(result.observations, 0);
        assert_eq!(result.unassigned, 0);
    }

    #[test]
    fn incompatible_observations_report_zero_usage() {
        let params = InsertModelParams::default();
        let candidate_edge = edge(100, 900);
        let candidates = vec![candidate(1000, &[candidate_edge])];
        // This edge is absent from the candidate, so the compatible class list
        // remains empty even though raw BSJ observations exist.
        let observations = vec![EmObservation {
            edges: BTreeSet::from([edge(100, 500)]),
            spans: Vec::new(),
            count: 2,
        }];
        let result = em_assign(
            &["iso1".to_string()],
            &candidates,
            &observations,
            &params,
            200,
            1e-9,
        );
        assert_eq!(result.observations, 2);
        assert_eq!(result.unassigned, 2);
        assert_eq!(result.usage, vec![0.0]);
        assert_eq!(result.expected_reads, vec![0.0]);
    }

    #[test]
    fn exclusion_span_veto_and_missing_edge_are_incompatible() {
        let shared = edge(100, 900);
        let candidate = candidate(1000, &[shared]);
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
        assert!(!observation_compatible_reference(&missing, &candidate));
        assert!(!observation_compatible_reference(&vetoed, &candidate));
        let compatible = EmObservation {
            edges: BTreeSet::from([shared]),
            spans: vec![(0, 120)],
            count: 1,
        };
        assert!(observation_compatible_reference(&compatible, &candidate));
    }

    /// Deterministic xorshift64 PRNG for the compatibility property test.
    ///
    /// No external dependency; the fixed seed keeps any failure reproducible
    /// across runs and machines.
    struct XorShift64(u64);

    impl XorShift64 {
        fn new(seed: u64) -> Self {
            // Zero is a fixed point of xorshift64, so force a nonzero state.
            XorShift64(seed | 1)
        }

        fn next_u64(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }

        /// Uniform value in `0..bound` (`bound >= 1`).
        fn below(&mut self, bound: u64) -> u64 {
            self.next_u64() % bound
        }

        /// Uniform value in the inclusive range `[lo, hi]`.
        fn range_usize(&mut self, lo: usize, hi: usize) -> usize {
            debug_assert!(lo <= hi);
            lo + (self.next_u64() as usize % (hi - lo + 1))
        }

        /// True with ~`percent`% probability (mod-100 granularity).
        fn chance(&mut self, percent: u64) -> bool {
            self.below(100) < percent
        }

        /// Random `MajorEdge` inside the 1..=5000 coordinate window with
        /// `donor_end < acceptor_start` and a random strand.
        fn random_edge(&mut self) -> MajorEdge {
            let donor_end = self.range_usize(1, 4999) as i32;
            let acceptor_start = self.range_usize(donor_end as usize + 1, 5000) as i32;
            let strand = if self.chance(50) { '+' } else { '-' };
            MajorEdge {
                donor_end,
                acceptor_start,
                strand,
            }
        }
    }

    #[test]
    fn bitmask_compatibility_pass_matches_reference_predicate() {
        // Property test for the locus-level bitmask compatibility pass: the
        // production `compatibility_classes` output must equal the legacy
        // pass driven by `observation_compatible_reference`, pair-by-pair and
        // class-for-class, across ≥ 2000 randomized loci (deterministic
        // xorshift64 PRNG; fixed seed keeps failures reproducible).
        let mut rng = XorShift64::new(0xC1C1_5EED_2026_1215);
        for locus_idx in 0..2000usize {
            // Universe: 1..=40 random edges (duplicates collapse in the
            // pass's `BTreeSet`-backed universe; the reference predicate is
            // indifferent to that representation).
            let universe_len = rng.range_usize(1, 40);
            let universe: Vec<MajorEdge> = (0..universe_len).map(|_| rng.random_edge()).collect();

            // Candidates: 1..=12, each a random subset of universe edges
            // (empty subsets exercise the vacuous-predicate path).
            let n_cand = rng.range_usize(1, 12);
            let candidates: Vec<EmCandidate> = (0..n_cand)
                .map(|_| EmCandidate {
                    edges: universe
                        .iter()
                        .copied()
                        .filter(|_| rng.chance(50))
                        .collect(),
                    length: rng.range_usize(100, 5000) as i32,
                })
                .collect();

            // Observations: 1..=8 per locus; edges are a random universe
            // subset with a ~10% chance of mixing in one guaranteed
            // out-of-universe edge (coordinates beyond 1..=5000 cannot exist
            // in the universe); 0..=6 unordered spans with start <= end; and
            // ingest counts 1..=3.
            let n_obs = rng.range_usize(1, 8);
            let observations: Vec<EmObservation> = (0..n_obs)
                .map(|_| {
                    let mut edges: BTreeSet<MajorEdge> = universe
                        .iter()
                        .copied()
                        .filter(|_| rng.chance(50))
                        .collect();
                    if rng.chance(10) {
                        let donor_end = rng.range_usize(6000, 6500) as i32;
                        let acceptor_start = donor_end + rng.range_usize(1, 400) as i32;
                        let strand = if rng.chance(50) { '+' } else { '-' };
                        edges.insert(MajorEdge {
                            donor_end,
                            acceptor_start,
                            strand,
                        });
                    }
                    let n_spans = rng.range_usize(0, 6);
                    let spans: Vec<(i32, i32)> = (0..n_spans)
                        .map(|_| {
                            let start = rng.range_usize(1, 5000) as i32;
                            let end = rng.range_usize(start as usize, 5000) as i32;
                            (start, end)
                        })
                        .collect();
                    EmObservation {
                        edges,
                        spans,
                        count: rng.range_usize(1, 3) as u64,
                    }
                })
                .collect();

            // (b) Full-pass equality with the legacy reference-driven pass:
            // classes, unassigned, and raw observation counts must match
            // exactly.
            let pass = compatibility_classes(&candidates, &observations);
            let mut ref_classes: BTreeMap<Vec<usize>, u64> = BTreeMap::new();
            let mut ref_unassigned = 0usize;
            let mut ref_raw = 0usize;
            for observation in &observations {
                ref_raw += observation.count as usize;
                let compatible: Vec<usize> = (0..candidates.len())
                    .filter(|&i| observation_compatible_reference(observation, &candidates[i]))
                    .collect();
                if compatible.is_empty() {
                    ref_unassigned += observation.count as usize;
                } else {
                    *ref_classes.entry(compatible).or_insert(0) += observation.count;
                }
            }
            assert_eq!(
                pass.classes, ref_classes,
                "locus {locus_idx}: class map differs (candidates {candidates:?}, \
                 observations {observations:?})"
            );
            assert_eq!(
                pass.unassigned, ref_unassigned,
                "locus {locus_idx}: unassigned differs"
            );
            assert_eq!(
                pass.raw_observations, ref_raw,
                "locus {locus_idx}: raw observation count differs"
            );

            // (a) Pairwise: feeding a single observation through the
            // production pass must yield exactly the reference predicate's
            // compatible-candidate set for every candidate.
            for observation in &observations {
                let single = compatibility_classes(&candidates, std::slice::from_ref(observation));
                let new_compatible: Vec<usize> = if single.unassigned == observation.count as usize
                {
                    assert!(single.classes.is_empty(), "locus {locus_idx}");
                    Vec::new()
                } else {
                    assert_eq!(single.unassigned, 0, "locus {locus_idx}");
                    assert_eq!(single.classes.len(), 1, "locus {locus_idx}");
                    let (key, &count) = single.classes.iter().next().expect("one class");
                    assert_eq!(count, observation.count, "locus {locus_idx}");
                    key.clone()
                };
                for (i, candidate) in candidates.iter().enumerate() {
                    let reference = observation_compatible_reference(observation, candidate);
                    assert_eq!(
                        new_compatible.contains(&i),
                        reference,
                        "locus {locus_idx}: pairwise mismatch at candidate {i} \
                         (obs {observation:?}, candidates {candidates:?})"
                    );
                }
            }
        }
    }

    #[test]
    fn out_of_universe_edge_and_anchor_boundaries_match_reference() {
        // Directed cases for the two mask pass corners: an observation edge
        // outside the locus universe (absent from every candidate) must
        // unassign, and the exclusion anchor boundaries
        // (`donor_end - anchor + 1` / `acceptor_start + anchor - 1`,
        // inclusive) must behave exactly like the reference predicate at ±1.
        let shared = edge(1000, 2000); // anchor interval [991, 2009]
        let other = edge(3000, 4000); // anchor interval [2991, 4009]
        let candidates = vec![
            candidate(2000, &[shared, other]),
            candidate(1500, &[shared]),
        ];

        // 1) Outside-universe edge: incompatible with every candidate.
        let outside = EmObservation {
            edges: BTreeSet::from([edge(5000, 6000)]),
            spans: Vec::new(),
            count: 2,
        };
        let pass = compatibility_classes(&candidates, std::slice::from_ref(&outside));
        assert_eq!(pass.raw_observations, 2);
        assert_eq!(pass.unassigned, 2);
        assert!(pass.classes.is_empty());
        assert!(!observation_compatible_reference(&outside, &candidates[0]));
        assert!(!observation_compatible_reference(&outside, &candidates[1]));

        // 2) Anchor-boundary spans: the probe spans decide only the shared
        // edge (the `other` edge's anchors are far away), so the reference
        // verdict and the pass's class/unassigned outcome must agree exactly
        // at the inclusive boundaries [991, 2009] and one base beyond.
        let boundary_cases: [(i32, i32, bool); 4] = [
            (991, 2009, true),  // exact inclusive coverage vetoes the edge
            (990, 2009, true),  // wider coverage still vetoes
            (992, 2009, false), // misses the left anchor by one base
            (991, 2008, false), // misses the right anchor by one base
        ];
        for (span_start, span_end, ref_veto) in boundary_cases {
            let observation = EmObservation {
                edges: BTreeSet::from([shared]),
                spans: vec![(span_start, span_end)],
                count: 1,
            };
            let reference0 = observation_compatible_reference(&observation, &candidates[0]);
            let reference1 = observation_compatible_reference(&observation, &candidates[1]);
            assert_eq!(
                reference0, !ref_veto,
                "reference veto at span ({span_start}, {span_end})"
            );
            assert_eq!(
                reference1, !ref_veto,
                "reference veto at span ({span_start}, {span_end})"
            );
            let pass = compatibility_classes(&candidates, &[observation]);
            if ref_veto {
                // Vetoed shared edge => incompatible with both candidates.
                assert_eq!(pass.unassigned, 1);
                assert!(pass.classes.is_empty());
            } else {
                // Unvetoed observed edge present in both candidates.
                assert_eq!(pass.unassigned, 0);
                assert_eq!(pass.classes.get(&vec![0, 1]), Some(&1));
            }
        }
    }

    /// Compares two `EmLocusResult`s bit-for-bit.
    ///
    /// The F1b split promises byte-identical EM output, so the comparison
    /// uses `f64::to_bits` instead of `==`: identical results must not
    /// merely compare equal, they must be the exact same doubles.
    fn assert_em_results_bitwise(left: &EmLocusResult, right: &EmLocusResult, context: &str) {
        assert_eq!(left.usage.len(), right.usage.len(), "{context}");
        for (i, (a, b)) in left.usage.iter().zip(&right.usage).enumerate() {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "{context}: usage bit mismatch at candidate {i}"
            );
        }
        for (i, (a, b)) in left
            .expected_reads
            .iter()
            .zip(&right.expected_reads)
            .enumerate()
        {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "{context}: expected_reads bit mismatch at candidate {i}"
            );
        }
        assert_eq!(left.classes, right.classes, "{context}");
    }

    #[test]
    fn em_assign_classes_matches_em_assign_bitwise() {
        // F1b property test: for identical `(candidates, capture, classes)`
        // input, the split core must reproduce `em_assign`'s usage and
        // expected reads bit-for-bit, including the metadata counters.
        // Random loci reuse the compatibility-pass generator so class keys
        // span the same shape distribution as production input (1-12
        // candidates, 0-40 universe edges, arbitrary class counts).
        let mut rng = XorShift64::new(0xF1B0_C1A5_5EED_2026);
        let params = InsertModelParams::default();
        for locus_idx in 0..600usize {
            let universe_len = rng.range_usize(1, 40);
            let universe: Vec<MajorEdge> = (0..universe_len).map(|_| rng.random_edge()).collect();
            let n_cand = rng.range_usize(1, 12);
            let candidates: Vec<EmCandidate> = (0..n_cand)
                .map(|_| EmCandidate {
                    edges: universe
                        .iter()
                        .copied()
                        .filter(|_| rng.chance(50))
                        .collect(),
                    // Lengths include 0 and negatives: capture may be 0.0,
                    // exercising the zero-capture zeroing branch in both
                    // entry points identically.
                    length: rng.below(3000) as i32 - 200,
                })
                .collect();
            let n_obs = rng.range_usize(0, 24);
            let observations: Vec<EmObservation> = (0..n_obs)
                .map(|_| EmObservation {
                    edges: universe
                        .iter()
                        .copied()
                        .filter(|_| rng.chance(40))
                        .collect(),
                    spans: (0..rng.range_usize(0, 6))
                        .map(|_| {
                            let a = rng.range_usize(1, 4900) as i32;
                            let b = a + rng.range_usize(0, 200) as i32;
                            (a, b)
                        })
                        .collect(),
                    count: rng.range_usize(1, 3) as u64,
                })
                .collect();
            let ids: Vec<String> = (0..n_cand).map(|i| i.to_string()).collect();
            let full = em_assign(
                &ids,
                &candidates,
                &observations,
                &params,
                // Production iteration budget (mirrors the caller's
                // constants; `ciri_as` keeps them private).
                200,
                1e-9,
            );
            let pass = compatibility_classes(&candidates, &observations);
            let capture: Vec<f64> = candidates
                .iter()
                .map(|c| bsj_pair_probability(c.length.max(0) as usize, &params))
                .collect();
            let split = em_assign_classes(
                &ids,
                &candidates,
                &capture,
                &pass.classes,
                pass.unassigned,
                pass.raw_observations,
                200,
                1e-9,
            );
            assert_em_results_bitwise(&full, &split, &format!("locus {locus_idx}"));
            assert_eq!(full.usage.len(), n_cand);
            assert_eq!(full.isoform_ids, ids);
        }

        // Directed case: two samples with identical class keys but different
        // observation sets are exactly the cohort memoization scenario; the
        // split core fed the shared class map twice must return identical
        // usage/expected_reads (and the unassigned/raw metadata is caller
        // state, not EM state).
        let shared = edge(100, 900);
        let private = edge(100, 500);
        let candidates = vec![
            candidate(1000, &[shared]),
            candidate(2000, &[shared, private]),
        ];
        let class_map: BTreeMap<Vec<usize>, u64> = BTreeMap::from([(vec![0, 1], 7)]);
        let capture: Vec<f64> = candidates
            .iter()
            .map(|c| bsj_pair_probability(c.length.max(0) as usize, &params))
            .collect();
        let ids: Vec<String> = (0..candidates.len()).map(|i| i.to_string()).collect();
        let a = em_assign_classes(&ids, &candidates, &capture, &class_map, 0, 7, 200, 1e-9);
        let b = em_assign_classes(&ids, &candidates, &capture, &class_map, 3, 10, 200, 1e-9);
        assert_em_results_bitwise(&a, &b, "identical class keys");
    }
}
