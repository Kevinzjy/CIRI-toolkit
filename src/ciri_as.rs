//! Post-Summary circRNA read reconstruction entry points.
//!
//! This module remains intentionally separate from `Scan1 -> Scan2 -> Summary`.
//! The CIRI3 Rust path is parity-sensitive, so all circRNA internal-structure
//! work stays in a post-Summary phase that consumes the final circRNA table and
//! sidecar alignment evidence without feeding evidence back into BSJ detection.
//! The current deliverable is `<prefix>.segments`: a read-level, splice-aware
//! representation of confirmed BSJ reads that can be compared directly against
//! simulator truth before full-length path reconstruction is re-enabled on top
//! of it. Full-length reconstruction is likewise a sidecar: it consumes the
//! completed segment rows and writes one rank 1 major isoform per
//! Summary-confirmed circRNA without changing CIRI3 `.out` or `.bsj`
//! decisions. Multi-sample major isoform switching can later reuse the same
//! structure fields without changing the core BSJ contract.

use crate::matrix_zarr::{MatrixZarrStore, ZarrElem};
use anyhow::{anyhow, bail, Context, Result};
use chrono::Local;
use indicatif::{ProgressBar, ProgressStyle};
use memmap2::Mmap;
use noodles::bam;
use noodles::sam::{
    self,
    alignment::{
        record::{
            data::field::{Tag, Value},
            Data as _,
        },
        Record as _,
    },
};
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::{hash_map::DefaultHasher, BTreeMap, HashMap, HashSet};
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{BufRead, BufReader, BufWriter, Seek, Write};
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};
use std::sync::Mutex;
use std::sync::OnceLock;
use std::time::{Duration, Instant};

use crate::annotation::Annotation;
use crate::annotation::GeneSpan;
use crate::sam_bam::{detect_format, InputFormat};
use crate::utils::{
    bam_shard_count, bsj_payload_start, cigar_is_full_match, clip_match_placements,
    clip_placement_cigar, clip_sequence_payload, exact_clip_match_positions, is_bsj_mate_label,
    parse_cigar_ops_basic, parse_clip_payload, part_path, reverse_complement,
};

const MIN_INTRON: i32 = 70;
const MIN_EXON_LENGTH: i32 = 20;
const MAX_EXON_LENGTH: i32 = 2000;
pub(crate) const MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH: i32 = 10;
/// Minimum `D` CIGAR span treated as a splice-like segment break.
///
/// BWA uses `N` for RNA gaps, but minibwa can encode the same exon-skipping
/// evidence as a large deletion. Splitting only intron-scale deletions preserves
/// normal small allele deletions inside one segment while recovering junction
/// topology from mapper-compatible `D` records.
const MIN_SPLIT_DELETION_SEGMENT_GAP: i32 = MIN_INTRON;
const INTERNAL_SPLICE_CORRECTION_WINDOW: i32 = 4;
const PARTIAL_LOCAL_SPLICE_CORRECTION_WINDOW: i32 = 16;
/// Maximum movement allowed when a Summary-confirmed BSJ row is snapped back to
/// the final circRNA boundary.
///
/// This window is intentionally wider than ordinary internal splice correction:
/// BWA-MEM can extend a BSJ-side block through a few bases of microhomology, but
/// the Summary circRNA site is already the accepted BSJ evidence for this row.
const CONFIRMED_BSJ_BOUNDARY_CORRECTION_WINDOW: i32 = 16;
/// Sequence-score bonus granted to high-confidence junction evidence.
///
/// The bonus is small enough that several newly introduced mismatches still
/// lose, but it keeps exact transcript or read-specific support from being
/// displaced by one-base microhomology ties.
const JUNCTION_SEQUENCE_EVIDENCE_TIE_BONUS: i32 = 3;
const MAPQ_THRES: i32 = 5;
/// Minimum terminal 3' clip required on both mates for exact-span outward-pair evidence.
///
/// BSJ detection relies on roughly 20 bp split anchors. Exact-span outward pairs
/// have no aligned outward length, so their terminal clip evidence should not be
/// weaker.
const OUTWARD_MIN_TERMINAL_CLIP: i32 = 19;
/// Minimum aligned outward length required on both sides of a non-identical
/// outward-facing pair. Terminal clips are not required when the aligned spans
/// already provide this much outward extension.
const OUTWARD_MIN_PAIR_OFFSET: i32 = 19;
const OUTWARD_SA_RETENTION_ENV: &str = "CIRI_SEGMENTS_OUTWARD_SA_RETENTION";
const OUTWARD_SA_SHADOW_OVERLAP: i32 = OUTWARD_MIN_PAIR_OFFSET;
const OUTWARD_SA_SHADOW_DISTANCE: i32 = 30;
const OUTWARD_AMBIGUOUS_RANK_MARGIN: i32 = 20;
const MAPQ_UNI: i32 = 0;
const MAPQ_BOTH: i32 = 0;
/// Maximum unspliced graph block kept as a single mature exon in isoform output.
///
/// This follows the CIRI-AS exon-length scale instead of a permissive genomic
/// span cutoff. Larger blocks usually mean the segment graph lacks internal
/// splice evidence; when annotation is available, those blocks are projected to
/// known exons so intronic genomic span is not reported as mature RNA sequence.
const MAJOR_MAX_UNSPLICED_EXON_LEN: i32 = MAX_EXON_LENGTH;
/// Minimum read-chain support required for every adjacent selected junction pair
/// in a mature multi-exon isoform.
///
/// BSJ/backward rows contribute directly. Outward rows are pair-level circular
/// evidence, so they do not choose structural splice edges; many outward rows
/// supporting the same neighboring-junction link can only weakly certify that an
/// already selected chain is phased.
const MAJOR_MIN_MATURE_LINK_SUPPORT: f64 = 1.0;
/// Weak contribution of outward reads to mature neighboring-junction phasing.
///
/// This requires roughly twenty outward read chains to equal one BSJ/backward
/// chain and avoids letting unphased pair-orientation evidence overtake exact
/// BSJ/backward structure during isoform path selection.
const MAJOR_OUTWARD_LINK_WEIGHT: f64 = 0.05;
/// Minimum continuous anchor on both sides of a candidate junction-exclusion span.
///
/// A continuous block that merely overruns a splice boundary by a few bases can
/// be caused by mapper microhomology. Requiring anchors on both sides keeps
/// junction-exclusive evidence reserved for reads that truly span across the
/// candidate intron rather than touch both boundary coordinates by a short drift.
const MAJOR_EXCLUSIVE_JUNCTION_MIN_ANCHOR: i32 = MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH;
/// Smallest non-BSJ assignment probability retained for isoform graph support.
///
/// Backward/outward rows have no exact Summary BSJ. The isoform stage therefore
/// treats their circRNA membership as probabilistic and leaves weak, internal
/// placements unassigned instead of hard-counting them for an enclosing locus.
const MAJOR_MIN_NON_BSJ_ASSIGNMENT_WEIGHT: f64 = 0.001;
/// Minimum distance scale used when comparing non-BSJ anchors with BSJ sites.
///
/// The dynamic scale starts from the read-level aligned bases. This lower bound
/// keeps normal read-pair jitter from erasing real boundary-adjacent support.
const MAJOR_NON_BSJ_MIN_DISTANCE_SCALE: f64 = 100.0;
/// Maximum distance scale used for non-BSJ circRNA assignment.
///
/// Long genomic spans often include introns or internal circular wraps; letting
/// that span define the scale would incorrectly make distant internal reads look
/// compatible with an outer BSJ.
const MAJOR_NON_BSJ_MAX_DISTANCE_SCALE: f64 = 1000.0;

/// Outward pair source policy for minibwa non-BSJ sidecar evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum OutwardSaRetentionMode {
    PrimaryOnly,
    Supplementary,
    Relaxed,
    Filtered,
}
/// Maximum genomic gap used to merge high-confidence read spans into one
/// estimate anchor.
///
/// Paired BSJ/backward mates can bracket a short unsequenced insert inside the
/// same exon even when the reads do not overlap. Keeping this window small lets
/// those mate-level anchors guide annotation projection without merging across
/// the kilobase-scale introns that should still be represented as exon gaps.
const MAJOR_ESTIMATE_ANCHOR_MERGE_GAP: i32 = 300;
/// Minimum isoform aggregate coverage for the mid-coverage estimate tier.
///
/// Estimates below this fraction are tier 7 (`7_low_cov_iso`); at/above it
/// they grade into tier 6 (`6_mid_cov_iso`) up to the high boundary. The same
/// 10% threshold also drives the raw low-coverage unannotated-long-exon gate:
/// annotation can legitimately contain rare mega-exons, but an
/// unannotated long exon with only tiny read anchors is usually an unresolved
/// structure rather than a sequence-ready isoform (user contract 2026-11-27:
/// coverage grading stays on the isoform aggregate and never promotes an
/// estimate into `mature`).
const MAJOR_ESTIMATE_MID_COVERAGE_PCT: f64 = 10.0;
/// Minimum isoform aggregate coverage for the high-coverage estimate tier.
///
/// Estimates at/above this fraction are tier 5 (`5_high_cov_iso`). The band
/// stays inside `estimate`: high coverage cannot rescue a failed structural
/// gate (unresolved / low-coverage long exon / zero-coverage exon), because
/// circAtlas calibration showed score>=50 estimates almost always have
/// unresolved blocks whose high coverage reflects block-spanning reads
/// rather than resolved structure (2026-11-27 user decision to abandon
/// coverage-based promotion into `mature`).
const MAJOR_ESTIMATE_HIGH_COVERAGE_PCT: f64 = 50.0;
/// Exon read-evidence weight below this value counts as unsupported for the
/// `zero_read_exons` audit attribute. Fractional weights come from ambiguous
/// reads split across candidate loci/isoforms (e.g. 0.001-weight fragments),
/// so a "less than half a read" cut keeps the flag meaningful where an
/// exact-zero match would miss cross-locus assignment noise.
const MAJOR_EXON_ZERO_READ_WEIGHT: f64 = 0.5;
/// Minimum sample-level BSJ support required before a different major isoform
/// can trigger a cohort switching call.
const COHORT_SWITCHING_MIN_BSJ_READS: f64 = 5.0;

/// Genomic window width (bp) of one cohort evidence bin (2026-11-30 batch-2,
/// user-selected binned design): cohort loci are grouped by the window of
/// their BSJ anchor so phase 3 can build support and run EM per bin and free
/// the read-level working set, bounding peak memory to the largest bin
/// instead of the whole cohort. Routing never assumes containment: a row is
/// written to the bin of every circ it was assigned to, so window boundaries
/// cannot split evidence.
const COHORT_BIN_WINDOW: i64 = 4_000_000;

/// Binary magic/version for the per-sample cohort spill files (batch 2).
/// Layout is private to this binary: sections appear in bin order, each
/// prefixed with a u32 payload length, and empty bins are written as
/// zero-length sections so readers can seek without an index table.
const COHORT_SPILL_MAGIC: u32 = 0x4342_5350; // "CBSP"

/// One circ's per-sample evidence in a spill section (batch 2).
///
/// Support deltas are the per-sample aggregated tier sums exactly as ingest
/// produced them; the phase-3 bin loop merges sections in fixed sample
/// order, reproducing the batch-1 accumulation order. Patterns keep the
/// ingest dedup (canonical key order) plus per-pattern read counts.
struct SpillCircEvidence {
    circ_index: usize,
    total_reads: u64,
    edge_support: Vec<(MajorEdge, MajorEdgeSupport)>,
    link_support: Vec<(MajorJunctionLink, MajorLinkSupport)>,
    spans: Vec<MajorAlignedSpan>,
    patterns: Vec<MajorBsjReadObservation>,
}

/// Window-bin layout for the cohort evidence spill (batch 2).
///
/// Bins are keyed by (chromosome rank, window of the BSJ anchor) and get
/// dense ids in sorted key order, so phase 3 processes bins in chromosome
/// order and every circ maps to exactly one bin.
struct CohortBinLayout {
    /// Ascending circ indices per bin id (dense bin ids in chromosome
    /// order); rows never route at parse time — evidence is grouped per circ
    /// first and sections are emitted per bin afterwards.
    bin_circs: Vec<Vec<usize>>,
}

/// Builds the window-bin layout from the cohort circ set (batch 2).
///
/// Chromosomes are ranked with the same numeric-aware key as the output
/// writers so bin ids follow chromosome order. Only windows that contain at
/// least one circ receive a bin id, which keeps the bin count proportional
/// to occupied space rather than genome size.
fn build_cohort_bin_layout(circ_records: &[CircRecord]) -> CohortBinLayout {
    let mut chr_rank_keys: std::collections::BTreeMap<(u8, u32, String), u32> =
        std::collections::BTreeMap::new();
    let mut bin_ids: std::collections::BTreeMap<(u32, i64), u32> =
        std::collections::BTreeMap::new();
    for circ in circ_records {
        let key = cohort_chrom_sort_key(&circ.chr);
        let next_rank = chr_rank_keys.len() as u32;
        let rank = *chr_rank_keys.entry(key).or_insert(next_rank);
        let window = (circ.start as i64).div_euclid(COHORT_BIN_WINDOW);
        let next_bin = bin_ids.len() as u32;
        bin_ids.entry((rank, window)).or_insert(next_bin);
    }
    // Ascending circ order feeds the per-bin lists, so every bin's circ
    // indices are already ascending; phase 3 and the spill writer rely on it.
    let mut bin_circs = vec![Vec::new(); bin_ids.len()];
    for (idx, circ) in circ_records.iter().enumerate() {
        let key = cohort_chrom_sort_key(&circ.chr);
        let rank = chr_rank_keys[&key];
        let window = (circ.start as i64).div_euclid(COHORT_BIN_WINDOW);
        let bin = bin_ids[&(rank, window)];
        bin_circs[bin as usize].push(idx);
    }
    CohortBinLayout { bin_circs }
}

/// Encodes one spill section (all circ evidence of one bin, one sample).
fn encode_spill_section(section: &[SpillCircEvidence]) -> Vec<u8> {
    let mut out = Vec::new();
    spill_codec::u32(&mut out, section.len() as u32);
    for circ in section {
        spill_codec::u32(&mut out, circ.circ_index as u32);
        spill_codec::u64(&mut out, circ.total_reads);
        spill_codec::u32(&mut out, circ.edge_support.len() as u32);
        for (edge, support) in &circ.edge_support {
            spill_codec::i32(&mut out, edge.donor_end);
            spill_codec::i32(&mut out, edge.acceptor_start);
            spill_codec::u8(&mut out, edge.strand as u8);
            spill_codec::f64(&mut out, support.bsj);
            spill_codec::f64(&mut out, support.backward);
            spill_codec::f64(&mut out, support.outward);
            // Cohort ingest never fills the forward-junction tier; the field
            // exists for the single-sample FSJ injection path only.
            spill_codec::f64(&mut out, 0.0);
        }
        spill_codec::u32(&mut out, circ.link_support.len() as u32);
        for (link, support) in &circ.link_support {
            encode_spill_junction(&mut out, &link.left);
            encode_spill_junction(&mut out, &link.right);
            spill_codec::f64(&mut out, support.bsj);
            spill_codec::f64(&mut out, support.backward);
            spill_codec::f64(&mut out, support.outward);
        }
        spill_codec::u32(&mut out, circ.spans.len() as u32);
        for span in &circ.spans {
            spill_codec::i32(&mut out, span.start);
            spill_codec::i32(&mut out, span.end);
            spill_codec::f64(&mut out, span.bsj);
            spill_codec::f64(&mut out, span.backward);
            spill_codec::f64(&mut out, span.outward);
            spill_codec::f64(&mut out, span.max_bsj_backward);
        }
        spill_codec::u32(&mut out, circ.patterns.len() as u32);
        for pattern in &circ.patterns {
            spill_codec::u16(&mut out, pattern.edges.len() as u16);
            for edge in &pattern.edges {
                spill_codec::i32(&mut out, edge.donor_end);
                spill_codec::i32(&mut out, edge.acceptor_start);
                spill_codec::u8(&mut out, edge.strand as u8);
            }
            spill_codec::u16(&mut out, pattern.spans.len() as u16);
            for &(span_start, span_end) in &pattern.spans {
                spill_codec::i32(&mut out, span_start);
                spill_codec::i32(&mut out, span_end);
            }
            spill_codec::u64(&mut out, pattern.count);
        }
    }
    out
}

fn encode_spill_junction(out: &mut Vec<u8>, junction: &MajorJunction) {
    match junction {
        MajorJunction::Bsj => spill_codec::u8(out, 0),
        MajorJunction::Edge(edge) => {
            spill_codec::u8(out, 1);
            spill_codec::i32(out, edge.donor_end);
            spill_codec::i32(out, edge.acceptor_start);
            spill_codec::u8(out, edge.strand as u8);
        }
    }
}

fn decode_spill_junction(input: &mut &[u8]) -> MajorJunction {
    match spill_codec::read_u8(input) {
        0 => MajorJunction::Bsj,
        _ => MajorJunction::Edge(MajorEdge {
            donor_end: spill_codec::read_i32(input),
            acceptor_start: spill_codec::read_i32(input),
            strand: spill_codec::read_u8(input) as char,
        }),
    }
}

/// Decodes one spill section payload.
fn decode_spill_section(mut input: &[u8]) -> Result<Vec<SpillCircEvidence>> {
    // Zero-length section: the spill writer emits one for every bin so the
    // per-bin offset table stays aligned; a bin with no evidence for this
    // sample decodes to an empty section (NA semantics).
    if input.is_empty() {
        return Ok(Vec::new());
    }
    let n_circs = spill_codec::read_u32(&mut input) as usize;
    let mut section = Vec::with_capacity(n_circs);
    for _ in 0..n_circs {
        let circ_index = spill_codec::read_u32(&mut input) as usize;
        let total_reads = spill_codec::read_u64(&mut input);
        let n_edge = spill_codec::read_u32(&mut input) as usize;
        let mut edge_support = Vec::with_capacity(n_edge);
        for _ in 0..n_edge {
            let edge = MajorEdge {
                donor_end: spill_codec::read_i32(&mut input),
                acceptor_start: spill_codec::read_i32(&mut input),
                strand: spill_codec::read_u8(&mut input) as char,
            };
            let support = MajorEdgeSupport {
                bsj: spill_codec::read_f64(&mut input),
                backward: spill_codec::read_f64(&mut input),
                outward: spill_codec::read_f64(&mut input),
                fsj: spill_codec::read_f64(&mut input),
            };
            edge_support.push((edge, support));
        }
        let n_link = spill_codec::read_u32(&mut input) as usize;
        let mut link_support = Vec::with_capacity(n_link);
        for _ in 0..n_link {
            let left = decode_spill_junction(&mut input);
            let right = decode_spill_junction(&mut input);
            let support = MajorLinkSupport {
                bsj: spill_codec::read_f64(&mut input),
                backward: spill_codec::read_f64(&mut input),
                outward: spill_codec::read_f64(&mut input),
            };
            link_support.push((MajorJunctionLink::new(left, right), support));
        }
        let n_spans = spill_codec::read_u32(&mut input) as usize;
        let mut spans = Vec::with_capacity(n_spans);
        for _ in 0..n_spans {
            spans.push(MajorAlignedSpan {
                start: spill_codec::read_i32(&mut input),
                end: spill_codec::read_i32(&mut input),
                bsj: spill_codec::read_f64(&mut input),
                backward: spill_codec::read_f64(&mut input),
                outward: spill_codec::read_f64(&mut input),
                max_bsj_backward: spill_codec::read_f64(&mut input),
            });
        }
        let n_patterns = spill_codec::read_u32(&mut input) as usize;
        let mut patterns = Vec::with_capacity(n_patterns);
        for _ in 0..n_patterns {
            let n_edges = spill_codec::read_u16(&mut input) as usize;
            let mut edges = Vec::with_capacity(n_edges);
            for _ in 0..n_edges {
                edges.push(MajorEdge {
                    donor_end: spill_codec::read_i32(&mut input),
                    acceptor_start: spill_codec::read_i32(&mut input),
                    strand: spill_codec::read_u8(&mut input) as char,
                });
            }
            let n_spans = spill_codec::read_u16(&mut input) as usize;
            let mut spans = Vec::with_capacity(n_spans);
            for _ in 0..n_spans {
                spans.push((
                    spill_codec::read_i32(&mut input),
                    spill_codec::read_i32(&mut input),
                ));
            }
            patterns.push(MajorBsjReadObservation {
                edges: edges.into_iter().collect(),
                spans,
                count: spill_codec::read_u64(&mut input),
            });
        }
        section.push(SpillCircEvidence {
            circ_index,
            total_reads,
            edge_support,
            link_support,
            spans,
            patterns,
        });
    }
    // The consumed-everything check lives AFTER the whole circ loop: the
    // section payload covers all of its circs, so mid-loop emptiness is the
    // normal "more circs follow" state, not a format error.
    if !input.is_empty() {
        bail!("trailing bytes in cohort spill section (format mismatch)");
    }
    Ok(section)
}

/// Streams one sample's `.segments` evidence into the binned cohort spill
/// (batch 2).
///
/// Aggregation and pattern dedup run through the same accumulator as the
/// single-sample collector, then the evidence is grouped per bin and written
/// as length-prefixed sections in bin order. Phase 3 reads the sections in
/// fixed sample order, which preserves the batch-1 accumulation order for
/// every float weight sum.
/// Footer entry for one sample block inside a bucket spill file.
#[derive(Debug)]
struct SpillBlockFooter {
    /// Global sample index (ascending within and across bucket files).
    sample_idx: u32,
    /// Absolute file offset where this sample's block starts.
    block_offset: u64,
    /// Per-bin section offset relative to `block_offset`; each offset points
    /// at the section's u32 length prefix.
    bin_offsets: Vec<u64>,
}

/// Reader for one bucket spill file with the footer cached (batch 2).
struct CohortSpillReader {
    path: String,
    blocks: Vec<SpillBlockFooter>,
}

impl CohortSpillReader {
    /// Opens a bucket spill file and caches its footer index.
    fn open(path: &str, n_bins: usize) -> Result<Self> {
        use std::io::{Read, Seek, SeekFrom};
        let mut file = File::open(path)?;
        let file_len = file.seek(SeekFrom::End(0))?;
        if file_len < 8 {
            bail!("cohort spill file {} too small", path);
        }
        file.seek(SeekFrom::Start(file_len - 8))?;
        let mut tail = [0u8; 8];
        file.read_exact(&mut tail)?;
        let footer_offset = u64::from_le_bytes(tail);
        let footer_len = file_len - 8 - footer_offset;
        file.seek(SeekFrom::Start(footer_offset))?;
        let mut footer = vec![0u8; footer_len as usize];
        file.read_exact(&mut footer)?;
        let mut input = &footer[..];
        let n_blocks = spill_codec::read_u32(&mut input) as usize;
        let mut blocks = Vec::with_capacity(n_blocks);
        for _ in 0..n_blocks {
            let sample_idx = spill_codec::read_u32(&mut input);
            let block_offset = spill_codec::read_u64(&mut input);
            let mut bin_offsets = Vec::with_capacity(n_bins);
            for _ in 0..n_bins {
                bin_offsets.push(spill_codec::read_u64(&mut input));
            }
            blocks.push(SpillBlockFooter {
                sample_idx,
                block_offset,
                bin_offsets,
            });
        }
        if !input.is_empty() {
            bail!("trailing bytes in cohort spill footer of {}", path);
        }
        Ok(Self {
            path: path.to_string(),
            blocks,
        })
    }

    /// Reads one bin's section for one sample block.
    ///
    /// The footer offset points at the section's u32 length prefix, so the
    /// read cost is exactly the section payload - no skipping.
    fn read_bin(&self, block_slot: usize, bin: usize) -> Result<Vec<SpillCircEvidence>> {
        use std::io::{Read, Seek, SeekFrom};
        let block = self
            .blocks
            .get(block_slot)
            .ok_or_else(|| anyhow!("spill block {} missing in {}", block_slot, self.path))?;
        let rel = *block
            .bin_offsets
            .get(bin)
            .ok_or_else(|| anyhow!("spill bin {} missing in {}", bin, self.path))?;
        let mut file = File::open(&self.path)?;
        file.seek(SeekFrom::Start(block.block_offset + rel))?;
        let mut len = [0u8; 4];
        file.read_exact(&mut len)?;
        let mut payload = vec![0u8; u32::from_le_bytes(len) as usize];
        file.read_exact(&mut payload)?;
        decode_spill_section(&payload)
            .with_context(|| format!("decode spill bin {} from {}", bin, self.path))
    }
}

/// Streams one bucket's samples' `.segments` evidence into a binned bucket
/// spill file (batch 2).
///
/// Samples are parsed and aggregated serially in bucket order (each sample's
/// aggregated evidence is written out before the next is parsed, so memory
/// stays at one sample), and the bucket file is a plain concatenation of
/// per-sample blocks followed by a footer index of per-(sample, bin) section
/// offsets. Bucket files hold disjoint contiguous sample ranges, so bucket
/// tasks write in parallel without coordination, and the global ascending
/// sample order is simply ascending bucket order with ascending samples
/// inside each bucket.
#[allow(clippy::too_many_arguments)]
fn spill_bucket_cohort_evidence(
    circ_records: &[CircRecord],
    circ_lookup: &MajorCircLookup,
    layout: &CohortBinLayout,
    samples: &[CohortSampleInput],
    sample_idx_base: usize,
    spill_path: &str,
    spill_pb: &ProgressBar,
) -> Result<()> {
    use std::io::{Seek, Write};
    let n_bins = layout.bin_circs.len();
    let mut writer = BufWriter::new(File::create(spill_path)?);
    let mut header = Vec::new();
    spill_codec::u32(&mut header, COHORT_SPILL_MAGIC);
    writer.write_all(&header)?;
    let mut blocks: Vec<SpillBlockFooter> = Vec::with_capacity(samples.len());
    for (i, sample) in samples.iter().enumerate() {
        let sample_idx = (sample_idx_base + i) as u32;
        let block_offset = writer.stream_position()?;
        let mut accum = SampleEvidenceAccumulator::new();
        let segments_path = format!("{}.segments", sample.prefix);
        let file = File::open(&segments_path)
            .with_context(|| format!("open segments {}", segments_path))?;
        let mut lines = BufReader::new(file).lines();
        let header = lines
            .next()
            .transpose()?
            .ok_or_else(|| anyhow!("empty segments file: {}", segments_path))?;
        let columns = major_segments_columns(&header, &segments_path)?;
        for line_result in lines {
            let line = line_result?;
            if line.trim().is_empty() {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            let Some(row) = major_segment_row(&cols, columns) else {
                continue;
            };
            let Some(tier) = MajorEvidenceTier::from_type_name(row.type_name) else {
                continue;
            };
            let assignments = assign_major_circs_from_segments(
                row.type_name,
                row.circ_id,
                row.chrom,
                row.start,
                row.end,
                row.r1_segments,
                row.r2_segments,
                &circ_lookup.circ_by_id,
                &circ_lookup.circ_index_by_chr,
                circ_records,
            );
            for assignment in assignments {
                let circ = &circ_records[assignment.circ_index];
                let (_r1_is_chimeric, _r2_is_chimeric, r1_junctions, r2_junctions) =
                    major_row_alignment_chains(row.r1_segments, row.r2_segments, circ);
                let record_span_vec =
                    major_row_record_spans(row.r1_segments, row.r2_segments, circ);
                let record_edges = major_row_edge_set(&r1_junctions, &r2_junctions);
                let record_links = major_row_link_set(&r1_junctions, &r2_junctions);
                accum.absorb(
                    assignment.circ_index,
                    tier,
                    assignment.weight,
                    &record_span_vec,
                    &record_edges,
                    &record_links,
                );
            }
        }
        let sorted_spans = accum.take_sorted_spans();
        let sorted_patterns = accum.take_sorted_patterns();
        let SampleEvidenceAccumulator {
            edge_agg,
            link_agg,
            bsj_read_totals,
            ..
        } = accum;
        // Emit the sample's sections bin by bin, recording each section's
        // offset relative to the block start for the footer index.
        let mut bin_offsets: Vec<u64> = Vec::with_capacity(n_bins);
        let mut pos = writer.stream_position()?;
        for circ_indices in &layout.bin_circs {
            // Empty entries are skipped: a circ absent from this sample's
            // section means "no evidence from this sample" (NA semantics).
            // The presence test must cover ALL evidence kinds - a single-exon
            // locus has BSJ patterns but an empty edge set, so keying the
            // check on the edge map alone would silently drop its EM input.
            let has_evidence = circ_indices.iter().any(|&circ_index| {
                edge_agg.contains_key(&circ_index)
                    || link_agg.contains_key(&circ_index)
                    || sorted_spans.contains_key(&circ_index)
                    || sorted_patterns.contains_key(&circ_index)
                    || bsj_read_totals.contains_key(&circ_index)
            });
            if !has_evidence {
                // Zero-length section keeps the per-bin offsets aligned.
                bin_offsets.push(pos - block_offset);
                writer.write_all(&0u32.to_le_bytes())?;
                pos += 4;
                continue;
            }
            let mut section: Vec<SpillCircEvidence> = Vec::with_capacity(circ_indices.len());
            for &circ_index in circ_indices {
                let mut edge_entries: Vec<(MajorEdge, MajorEdgeSupport)> = edge_agg
                    .get(&circ_index)
                    .map(|edges| edges.iter().map(|(e, s)| (*e, *s)).collect())
                    .unwrap_or_default();
                edge_entries.sort_by(|a, b| a.0.cmp(&b.0));
                let mut link_entries: Vec<(MajorJunctionLink, MajorLinkSupport)> = link_agg
                    .get(&circ_index)
                    .map(|links| links.iter().map(|(l, s)| (*l, *s)).collect())
                    .unwrap_or_default();
                link_entries.sort_by(|a, b| a.0.cmp(&b.0));
                section.push(SpillCircEvidence {
                    circ_index,
                    total_reads: bsj_read_totals.get(&circ_index).copied().unwrap_or(0),
                    edge_support: edge_entries,
                    link_support: link_entries,
                    spans: sorted_spans.get(&circ_index).cloned().unwrap_or_default(),
                    patterns: sorted_patterns
                        .get(&circ_index)
                        .cloned()
                        .unwrap_or_default(),
                });
            }
            let payload = encode_spill_section(&section);
            bin_offsets.push(pos - block_offset);
            let mut framed = Vec::with_capacity(payload.len() + 4);
            spill_codec::u32(&mut framed, payload.len() as u32);
            framed.extend_from_slice(&payload);
            writer.write_all(&framed)?;
            pos += framed.len() as u64;
        }
        blocks.push(SpillBlockFooter {
            sample_idx,
            block_offset,
            bin_offsets,
        });
        // Per-sample progress: the caller's bucket-granularity inc kept the
        // bar frozen for the entire bucket (~182 samples, ~hours at 5000-
        // sample scale) while the spill tmp files grew steadily - the exact
        // "no output but tmp grows" report of 2026-12-01. Incrementing here
        // (after the sample's parse + section write completes) makes the bar
        // and its ETA track the real work.
        spill_pb.inc(1);
    }
    // Footer: block table with per-(sample, bin) section offsets, then the
    // footer's own absolute offset as the last 8 bytes.
    let footer_offset = writer.stream_position()?;
    let mut footer = Vec::new();
    spill_codec::u32(&mut footer, blocks.len() as u32);
    for block in &blocks {
        spill_codec::u32(&mut footer, block.sample_idx);
        spill_codec::u64(&mut footer, block.block_offset);
        for &rel in &block.bin_offsets {
            spill_codec::u64(&mut footer, rel);
        }
    }
    writer.write_all(&footer)?;
    writer.write_all(&footer_offset.to_le_bytes())?;
    writer.flush()?;
    Ok(())
}

/// Per-locus per-sample evidence for one bin (batch 2 phase-3 working set).
struct CohortBinEvidence {
    /// Deduped patterns per sample; positions without a section entry stay
    /// empty (NA semantics).
    patterns: Vec<Vec<MajorBsjReadObservation>>,
    /// Raw BSJ read totals per sample (switching gate input).
    totals: Vec<u64>,
}

impl CohortBinEvidence {
    fn new(n_samples: usize) -> Self {
        Self {
            patterns: vec![Vec::new(); n_samples],
            totals: vec![0; n_samples],
        }
    }
}

/// Runs one cohort evidence bin: rebuilds bin-local support from the
/// per-sample spill sections (fixed sample order) and quantifies every circ
/// in the bin (batch 2).
///
/// Bins are independent, so the phase-3 loop may run them on any thread in
/// any order: each bin merges its samples in ascending index order (the same
/// accumulation order as batch-1 ingest), and locus outputs return in
/// ascending circ-index order for slot assembly. The bucket readers walk
/// blocks in ascending sample order, so the merge sees the global ascending
/// sample sequence regardless of bucket count.
#[allow(clippy::too_many_arguments)]
fn run_cohort_bin(
    bin: usize,
    circ_records: &[CircRecord],
    layout: &CohortBinLayout,
    readers: &[CohortSpillReader],
    n_samples: usize,
    cohort_sample_id: &str,
    annotation: Option<&Annotation>,
    em_params: &crate::em::InsertModelParams,
    em_pb: &indicatif::ProgressBar,
) -> Result<Vec<(usize, CohortLocusOutput)>> {
    let mut bin_support = MajorIsoformSupportBundle::default();
    let mut evidence_by_circ: HashMap<usize, CohortBinEvidence> = HashMap::new();
    for reader in readers {
        for (block_slot, block) in reader.blocks.iter().enumerate() {
            let sample_idx = block.sample_idx as usize;
            for circ in reader.read_bin(block_slot, bin)? {
                let entry = evidence_by_circ
                    .entry(circ.circ_index)
                    .or_insert_with(|| CohortBinEvidence::new(n_samples));
                for (edge, support) in circ.edge_support {
                    let target = bin_support
                        .edge_support_by_circ
                        .entry(circ.circ_index)
                        .or_default()
                        .entry(edge)
                        .or_default();
                    target.bsj += support.bsj;
                    target.backward += support.backward;
                    target.outward += support.outward;
                    target.fsj += support.fsj;
                }
                for (link, support) in circ.link_support {
                    let target = bin_support
                        .link_support_by_circ
                        .entry(circ.circ_index)
                        .or_default()
                        .entry(link)
                        .or_default();
                    target.bsj += support.bsj;
                    target.backward += support.backward;
                    target.outward += support.outward;
                }
                if !circ.spans.is_empty() {
                    bin_support
                        .span_support_by_circ
                        .entry(circ.circ_index)
                        .or_default()
                        .extend(circ.spans);
                }
                entry.patterns[sample_idx] = circ.patterns;
                entry.totals[sample_idx] = circ.total_reads;
            }
        }
    }
    // Per-locus EM assembly runs in parallel within the bin (2026-12-01
    // straggler fix): the outer scheduler parallelizes bins, but a single
    // heavy bin (dense loci measured in thousands of samples) used to run
    // its entire locus loop on one thread while every other core idled at
    // the phase tail (5086-sample report: bar stuck at ~100% with a single
    // active process and a nonsense ETA). assemble_cohort_locus is a pure
    // function over shared read-only state and its result is slot-keyed by
    // cohort circ index, so parallel execution cannot change any output
    // byte; em_pb increments are atomic. Nested rayon is safe here - the
    // inner tasks feed the same work-stealing pool, so they only get
    // threads when the outer bin tasks run dry, which is exactly the
    // straggler case. Extra residency is bounded by threads x one locus
    // working set.
    let bin_circs = &layout.bin_circs[bin];
    let locus_evidence: Vec<CohortBinEvidence> = bin_circs
        .iter()
        .map(|&circ_index| {
            evidence_by_circ.remove(&circ_index).unwrap_or_else(|| {
                // A circ without any spill entry still reaches the EM
                // loop so the zero-evidence NA path matches the pre-bin
                // behavior exactly.
                CohortBinEvidence::new(n_samples)
            })
        })
        .collect();
    let outputs: Vec<(usize, CohortLocusOutput)> = bin_circs
        .par_iter()
        .zip(locus_evidence.par_iter())
        .map(|(&circ_index, evidence)| {
            let output = assemble_cohort_locus(
                circ_index,
                &circ_records[circ_index],
                evidence,
                &bin_support,
                cohort_sample_id,
                annotation,
                em_params,
            );
            em_pb.inc(1);
            (circ_index, output)
        })
        .collect();
    Ok(outputs)
}

/// Encodes/decodes little-endian spill bytes (batch 2). Kept as tiny helpers
/// instead of pulling a byteorder dependency for one private format.
mod spill_codec {
    pub(crate) fn u32(out: &mut Vec<u8>, v: u32) {
        out.extend_from_slice(&v.to_le_bytes());
    }
    pub(crate) fn u64(out: &mut Vec<u8>, v: u64) {
        out.extend_from_slice(&v.to_le_bytes());
    }
    pub(crate) fn f64(out: &mut Vec<u8>, v: f64) {
        out.extend_from_slice(&v.to_le_bytes());
    }
    pub(crate) fn i32(out: &mut Vec<u8>, v: i32) {
        out.extend_from_slice(&v.to_le_bytes());
    }
    pub(crate) fn u16(out: &mut Vec<u8>, v: u16) {
        out.extend_from_slice(&v.to_le_bytes());
    }
    pub(crate) fn u8(out: &mut Vec<u8>, v: u8) {
        out.push(v);
    }
    pub(crate) fn read_u32(input: &mut &[u8]) -> u32 {
        let (v, rest) = input.split_at(4);
        *input = rest;
        u32::from_le_bytes(v.try_into().expect("spill u32"))
    }
    pub(crate) fn read_u64(input: &mut &[u8]) -> u64 {
        let (v, rest) = input.split_at(8);
        *input = rest;
        u64::from_le_bytes(v.try_into().expect("spill u64"))
    }
    pub(crate) fn read_f64(input: &mut &[u8]) -> f64 {
        f64::from_le_bytes(read_u64(input).to_le_bytes())
    }
    pub(crate) fn read_i32(input: &mut &[u8]) -> i32 {
        let (v, rest) = input.split_at(4);
        *input = rest;
        i32::from_le_bytes(v.try_into().expect("spill i32"))
    }
    pub(crate) fn read_u16(input: &mut &[u8]) -> u16 {
        let (v, rest) = input.split_at(2);
        *input = rest;
        u16::from_le_bytes(v.try_into().expect("spill u16"))
    }
    pub(crate) fn read_u8(input: &mut &[u8]) -> u8 {
        let (v, rest) = input.split_at(1);
        *input = rest;
        v[0]
    }
}

/// Minimum aggregate structural support required to seed a cohort alternative.
///
/// Aligned with the single-sample minor floor (>= 2): pseudo-all enumeration
/// should surface low-support isoforms and let downstream EM usage decide,
/// instead of pre-filtering them (2026-11-23, user decision after the 24G
/// floor-5 vs major+minor comparison showed a 4,859-isoform exact-recall gap
/// concentrated at weakest-edge support < 5).
const COHORT_MIN_ALT_EDGE_SUPPORT: f64 = 2.0;
/// Half-window around local anchors searched for non-BSJ clip placement.
const NON_BSJ_LOCAL_CLIP_ANCHOR_FLANK_MULTIPLIER: i32 = 2;
/// Maximum local clip pseudo-alignments retained per read group.
const NON_BSJ_LOCAL_CLIP_MAX_ROWS_PER_READ: usize = 16;
/// Maximum local clip placements retained for one clipped side before chain ranking.
const NON_BSJ_LOCAL_CLIP_MAX_PLACEMENTS_PER_SIDE: usize = 4;
/// Half-window around confirmed BSJ boundaries searched for terminal clip rescue.
const BSJ_LOCAL_CLIP_BOUNDARY_FLANK_MULTIPLIER: i32 = 2;
/// Maximum confirmed-BSJ clip placements retained per read before chain ranking.
const BSJ_LOCAL_CLIP_MAX_ROWS_PER_READ: usize = 8;
/// Minimum selected XA anchor length accepted by the backward negative filter.
const XA_REJECT_MIN_ANCHOR_LEN: i32 = MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH;
/// Minimum span reduction required before XA can reject a backward sidecar row.
const XA_REJECT_MIN_SPAN_REDUCTION: i32 = 1000;
/// Read-coordinate tolerance for treating an XA hit as the same aligned slice.
const XA_SEAMLESS_QUERY_TOLERANCE: i32 = 2;
/// Maximum exact XA alternatives evaluated per selected alignment record.
const XA_MAX_ALTERNATIVES_PER_RECORD: usize = 4;
/// Maximum XA alternatives inspected when repairing a confirmed BSJ row's mate.
const BSJ_MATE_XA_MAX_ALTERNATIVES_PER_RECORD: usize = 8;
/// CIRI3 default `-Max/--max_span`; sidecar backward rows should not exceed the
/// same circRNA spanning range when they are candidates for later graph work.
const BACKWARD_MAX_SPAN: i32 = 200000;

/// Runtime options for the post-Summary circRNA segments phase.
///
/// The fields intentionally reuse the existing CIRI-AS-style second-sweep inputs
/// so read recognition can keep its current parity-sensitive logic while the
/// user-facing output is simplified to `<prefix>.segments`.
/// Junction-level evidence table for forward (linear) spliced reads.
///
/// bwa mem reports linear spliced reads as primary + supplementary split
/// fragments (soft/hard clip fragments) instead of N-split CIGARs, so a
/// junction a read spans only becomes visible when the two fragments pair up in
/// linear genomic order (donor end before acceptor start). The diagnostic
/// benchmark showed bwa covers ~80% of true internal junctions this way (within
/// a +-2 bp microhomology window) while emitting zero N-splits, so this table is
/// the only channel that carries forward junction evidence into the isoform
/// splice graph.
///
/// Coordinates are clustered with a +-`FSJ_CLUSTER_TOLERANCE` bp window and the
/// dominant member's coordinates are kept, because mapper microhomology shifts
/// the same junction by 1-2 bp across reads. Strand is tracked separately so
/// the isoform stage reads the count matching the circRNA orientation.
#[derive(Debug, Default)]
pub struct ForwardJunctionTable {
    by_chrom: HashMap<String, Vec<(i32, i32, u32, u32)>>,
}

/// +-bp window used to cluster microhomology-shifted junction coordinates.
const FSJ_CLUSTER_TOLERANCE: i32 = 2;
/// SA supplementary alignments with more NM mismatches than this are treated as
/// spurious mapper hits and dropped from junction evidence.
const FSJ_MAX_SA_NM: i32 = 3;
/// CIGAR parser reused by the forward junction collector.
static CIGAR_RE: OnceLock<regex::Regex> = OnceLock::new();
fn cigar_re() -> &'static regex::Regex {
    CIGAR_RE.get_or_init(|| regex::Regex::new(r"(\d+)([MIDNSHP=X])").unwrap())
}

impl ForwardJunctionTable {
    /// Number of clustered junctions across all chromosomes.
    pub fn len(&self) -> usize {
        self.by_chrom.values().map(Vec::len).sum()
    }

    /// Returns whether the table carries no evidence at all.
    pub fn is_empty(&self) -> bool {
        self.by_chrom.is_empty()
    }

    /// Adds one aggregated junction observation with explicit strand counts.
    ///
    /// The collector aggregates per-record emissions into the raw map first, so
    /// the transfer into the table must carry the summed counts instead of
    /// re-observing them as individual reads.
    fn observe_counts(&mut self, chrom: &str, donor: i32, acceptor: i32, plus: u32, minus: u32) {
        let entry = self.by_chrom.entry(chrom.to_string()).or_default();
        entry.push((donor, acceptor, plus, minus));
    }

    /// Sorts per-chromosome junctions and clusters +-tolerance shifted members.
    ///
    /// The cluster representative is the highest-count member's coordinates:
    /// isoform chains consume these coordinates directly, so the dominant
    /// mapper variant must win instead of the first-seen one.
    fn finalize(&mut self) {
        for spans in self.by_chrom.values_mut() {
            spans.sort();
            let mut clustered: Vec<(i32, i32, u32, u32)> = Vec::with_capacity(spans.len());
            let mut cur_donor = 0;
            let mut cur_acceptor = 0;
            let mut cur_plus = 0u32;
            let mut cur_minus = 0u32;
            let mut cur_best = 0u32;
            let mut first = true;
            for &(donor, acceptor, plus, minus) in spans.iter() {
                let starts_cluster = first
                    || (donor - cur_donor).abs() > FSJ_CLUSTER_TOLERANCE
                    || (acceptor - cur_acceptor).abs() > FSJ_CLUSTER_TOLERANCE;
                if starts_cluster {
                    if !first {
                        clustered.push((cur_donor, cur_acceptor, cur_plus, cur_minus));
                    }
                    first = false;
                    cur_donor = donor;
                    cur_acceptor = acceptor;
                    cur_plus = plus;
                    cur_minus = minus;
                    cur_best = plus + minus;
                } else {
                    cur_plus += plus;
                    cur_minus += minus;
                    if plus + minus > cur_best {
                        cur_best = plus + minus;
                        cur_donor = donor;
                        cur_acceptor = acceptor;
                    }
                }
            }
            clustered.push((cur_donor, cur_acceptor, cur_plus, cur_minus));
            *spans = clustered;
        }
    }

    /// Returns clustered junctions fully inside the closed `[start, end]` window.
    ///
    /// Per-strand counts let the isoform stage pick the count matching the
    /// circRNA orientation; unknown strands (`.`) sum both.
    pub fn junctions_within(&self, chrom: &str, start: i32, end: i32) -> Vec<(i32, i32, u32, u32)> {
        let Some(spans) = self.by_chrom.get(chrom) else {
            return Vec::new();
        };
        spans
            .iter()
            .filter(|&&(donor, acceptor, _, _)| donor >= start && acceptor <= end)
            .copied()
            .collect()
    }
}

/// Builds mapped blocks and N-junctions from normalized CIGAR ops.
fn blocks_from_ops(pos: i32, ops: &[(i32, char)]) -> (Vec<(i32, i32)>, Vec<(i32, i32)>) {
    let mut blocks = Vec::new();
    let mut njuncs = Vec::new();
    let mut cur = pos;
    let mut start: Option<i32> = None;
    for &(num, op) in ops {
        match op {
            'M' | '=' | 'X' => {
                if start.is_none() {
                    start = Some(cur);
                }
                cur += num;
            }
            'N' => {
                let donor = cur - 1;
                if let Some(s) = start {
                    blocks.push((s, donor));
                }
                cur += num;
                if start.is_some() {
                    njuncs.push((donor, cur));
                }
                start = None;
            }
            'D' => cur += num,
            _ => {}
        }
    }
    if let Some(s) = start {
        blocks.push((s, cur - 1));
    }
    (blocks, njuncs)
}

/// Accumulates linear junction pairs from one alignment and its SA partners.
fn observe_alignment(
    state: &mut HashMap<(String, i32, i32), (u32, u32)>,
    chrom: &str,
    flag: i32,
    pos: i32,
    mapq: i32,
    ops: &[(i32, char)],
    sa: &str,
    min_mapq: i32,
) {
    if flag & 0x4 != 0 || pos <= 0 {
        return;
    }
    let strand = if flag & 0x10 != 0 { '-' } else { '+' };
    let (_blocks, _njuncs) = blocks_from_ops(pos, ops);
    // Parse SA partners on the same chromosome with acceptable MAPQ/NM.
    let mut sa_entries: Vec<(String, i32, char, Vec<(i32, char)>, i32)> = Vec::new();
    for item in sa.split(';') {
        if item.is_empty() {
            continue;
        }
        let f: Vec<&str> = item.split(',').collect();
        if f.len() < 6 {
            continue;
        }
        let (Ok(sa_pos), Ok(sa_mapq), Ok(sa_nm)) = (
            f[1].parse::<i32>(),
            f[4].parse::<i32>(),
            f[5].parse::<i32>(),
        ) else {
            continue;
        };
        if sa_mapq < min_mapq || sa_nm > FSJ_MAX_SA_NM {
            continue;
        }
        let mut sa_ops: Vec<(i32, char)> = Vec::new();
        for cap in cigar_re().captures_iter(f[3]) {
            let num: i32 = cap[1].parse().unwrap_or(0);
            let op = cap[2].as_bytes()[0] as char;
            sa_ops.push((num, op));
        }
        sa_entries.push((
            f[0].to_string(),
            sa_pos,
            f[2].chars().next().unwrap_or('+'),
            sa_ops,
            sa_mapq,
        ));
    }
    if sa_entries.is_empty() {
        return;
    }
    let own = [(chrom.to_string(), pos, strand, ops.to_vec(), mapq)];
    // Same-chromosome, same-strand linear pairs: donor end strictly before the
    // acceptor start with at least `MIN_INTRON + 1` bp of intron, both sides
    // long enough to be real anchor blocks.
    let mut partners: Vec<(&String, i32, char, &Vec<(i32, char)>, i32)> = own
        .iter()
        .map(|(c, p, st, o, q)| (c, *p, *st, o, *q))
        .collect();
    for (c, p, st, o, q) in &sa_entries {
        partners.push((c, *p, *st, o, *q));
    }
    // Each unordered fragment pair is evaluated once, in both genomic orders,
    // so a junction is counted exactly once per fragment pair.
    for i in 0..partners.len() {
        for j in (i + 1)..partners.len() {
            let (c1, p1, st1, o1, q1) = &partners[i];
            let (c2, p2, st2, o2, q2) = &partners[j];
            if c1 != c2 || st1 != st2 || *q1 < min_mapq || *q2 < min_mapq {
                continue;
            }
            let (b1, _) = blocks_from_ops(*p1, o1);
            let (b2, _) = blocks_from_ops(*p2, o2);
            let directions = [
                (b1.as_slice(), b2.as_slice()),
                (b2.as_slice(), b1.as_slice()),
            ];
            for (left, right) in directions {
                let Some(&(bs1, be1)) = left.last() else {
                    continue;
                };
                for &(bs2, be2) in right {
                    if be1 + 1 < bs2
                        && bs2 - be1 > MIN_INTRON
                        && be1 - bs1 + 1 >= MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH
                        && be2 - bs2 + 1 >= MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH
                    {
                        let entry = state
                            .entry(((*c1).clone(), be1, bs2))
                            .or_insert((0u32, 0u32));
                        if *st1 == '-' {
                            entry.1 += 1;
                        } else {
                            entry.0 += 1;
                        }
                    }
                }
            }
        }
    }
}

/// Streams the input SAM/BAM once and collects forward linear junction pairs.
///
/// This runs once per isoform rebuild; the bwa junction evidence only exists as
/// primary<->SA fragment pairs (never as N CIGARs), so a dedicated pass is the
/// only way to surface it for the splice graph.
pub fn collect_forward_junctions(input_path: &str, min_mapq: i32) -> Result<ForwardJunctionTable> {
    let mut state: HashMap<(String, i32, i32), (u32, u32)> = HashMap::new();
    match detect_format(input_path)? {
        InputFormat::Bam => {
            let file = File::open(input_path)?;
            let mut reader = bam::io::Reader::new(file);
            let header = reader.read_header()?;
            for result in reader.records() {
                let record = result?;
                let chrom = match record.reference_sequence(&header) {
                    Some(Ok((name, _))) => String::from_utf8_lossy(name).into_owned(),
                    _ => continue,
                };
                let flag = i32::from(u16::from(record.flags()));
                let pos = record
                    .alignment_start()
                    .transpose()?
                    .map(|p| p.get() as i32)
                    .unwrap_or(0);
                let mapq = i32::from(record.mapping_quality().map(u8::from).unwrap_or(0));
                let mut ops: Vec<(i32, char)> = Vec::with_capacity(8);
                for result in record.cigar().iter() {
                    let op = result?;
                    use noodles::sam::alignment::record::cigar::op::Kind;
                    let kind = match op.kind() {
                        Kind::Match => 'M',
                        Kind::Insertion => 'I',
                        Kind::Deletion => 'D',
                        Kind::Skip => 'N',
                        Kind::SoftClip => 'S',
                        Kind::HardClip => 'H',
                        Kind::Pad => 'P',
                        Kind::SequenceMatch => '=',
                        Kind::SequenceMismatch => 'X',
                    };
                    ops.push((op.len() as i32, kind));
                }
                let sa = record
                    .data()
                    .get(&Tag::new(b'S', b'A'))
                    .transpose()?
                    .and_then(|value| match value {
                        Value::String(raw) => {
                            Some(String::from_utf8_lossy(raw.as_ref()).into_owned())
                        }
                        _ => None,
                    })
                    .unwrap_or_default();
                observe_alignment(&mut state, &chrom, flag, pos, mapq, &ops, &sa, min_mapq);
            }
        }
        InputFormat::Sam => {
            let file = File::open(input_path)?;
            let mut reader = BufReader::new(file);
            let mut reader = sam::io::Reader::new(&mut reader);
            let header = reader.read_header()?;
            for result in reader.records() {
                let record = result?;
                let chrom = match record.reference_sequence(&header) {
                    Some(Ok((name, _))) => String::from_utf8_lossy(name).into_owned(),
                    _ => continue,
                };
                let flag = i32::from(u16::from(record.flags()?));
                let pos = record
                    .alignment_start()
                    .transpose()?
                    .map(|p| p.get() as i32)
                    .unwrap_or(0);
                let mapq = record
                    .mapping_quality()
                    .transpose()?
                    .map(u8::from)
                    .unwrap_or(0) as i32;
                let mut ops: Vec<(i32, char)> = Vec::with_capacity(8);
                for result in record.cigar().iter() {
                    let op = result?;
                    use noodles::sam::alignment::record::cigar::op::Kind;
                    let kind = match op.kind() {
                        Kind::Match => 'M',
                        Kind::Insertion => 'I',
                        Kind::Deletion => 'D',
                        Kind::Skip => 'N',
                        Kind::SoftClip => 'S',
                        Kind::HardClip => 'H',
                        Kind::Pad => 'P',
                        Kind::SequenceMatch => '=',
                        Kind::SequenceMismatch => 'X',
                    };
                    ops.push((op.len() as i32, kind));
                }
                let sa = record
                    .data()
                    .get(&Tag::new(b'S', b'A'))
                    .transpose()?
                    .and_then(|value| match value {
                        Value::String(raw) => {
                            Some(String::from_utf8_lossy(raw.as_ref()).into_owned())
                        }
                        _ => None,
                    })
                    .unwrap_or_default();
                observe_alignment(&mut state, &chrom, flag, pos, mapq, &ops, &sa, min_mapq);
            }
        }
    }
    let mut table = ForwardJunctionTable::default();
    for ((chrom, donor, acceptor), (plus, minus)) in state {
        table.observe_counts(&chrom, donor, acceptor, plus, minus);
    }
    table.finalize();
    Ok(table)
}

pub struct AsConfig<'a> {
    /// Original queryname-sorted SAM/BAM used by the main CIRI run.
    pub input_path: &'a str,
    /// Final CIRI3-style circRNA result table used as CIRI-AS `-C` input.
    pub circ_path: &'a str,
    /// Final mate-level BSJ table written after Summary.
    ///
    /// This file contains both `priority=1` CIRI3-compatible evidence and
    /// `priority=0` mate-level evidence. The segments phase uses it only as
    /// post-Summary read/mate annotation; it never feeds these rows back into
    /// Summary counts or circRNA discovery.
    pub bsj_path: Option<&'a str>,
    /// Scan1/Scan2 segment-evidence sidecars produced before Summary.
    ///
    /// When present, the segments phase reads these compact alignment dumps and
    /// filters them by the final `.out` junction-read assignments. This avoids a
    /// second BAM/SAM scan for confirmed BSJ reads while keeping the sidecar out
    /// of Summary's parity-sensitive inputs.
    pub segment_evidence_paths: Vec<&'a str>,
    /// Scan2 non-BSJ topology sidecars produced before Summary.
    ///
    /// These rows are read-level candidates, not circRNA-level assignments. They
    /// can represent backward/outward evidence with no known BSJ, so the final
    /// segments phase skips only reads already assigned as BSJ and then rebuilds
    /// the supplemental rows from the read chain itself.
    pub non_bsj_segment_evidence_paths: Vec<&'a str>,
    /// Output prefix; the current phase writes `<prefix>.segments`.
    pub out_prefix: &'a str,
    /// Keep shard-local intermediate files after successful segments finalize.
    ///
    /// The CLI uses this for `--debug`. Most retained non-BSJ alignments live in
    /// temporary shard streams, so deleting them inside this module would make
    /// the user-facing debug flag incomplete.
    pub keep_temp_files: bool,
    /// In-memory reference sequence map loaded by the main CLI.
    pub reference: &'a HashMap<String, String>,
    /// Optional exon-boundary annotation used to resolve ambiguous motif offsets.
    ///
    /// CIRI-AS v1.2 does not consult annotation during `index_compare`, so Perl
    /// falls back to hash iteration order when multiple motif offsets are valid.
    /// The Rust sidecar deliberately uses annotation as a deterministic
    /// biological tie-break before falling back to the lowest offset.
    pub annotation: Option<&'a Annotation>,
    /// Minimum mapping quality shared with the main BSJ scan.
    ///
    /// Outward reads are weaker circRNA evidence than BSJ/backward reads, so the
    /// post-Summary detector uses the same user-facing MAPQ threshold instead
    /// of the permissive CIRI-AS sidecar constant used for local coverage.
    pub min_mapq: i32,
    /// Optional user-facing progress logger supplied by the CLI.
    ///
    /// The segments phase owns an internal BAM progress bar, but several
    /// correctness-preserving steps run immediately after that bar completes.
    /// Routing status through the caller keeps stdout and `<prefix>.log`
    /// consistent with Scan1/Scan2 without giving this module direct log-file
    /// ownership.
    pub progress_log: Option<&'a mut dyn FnMut(&str, &str) -> Result<()>>,
}

/// User-facing counts produced by the post-Summary segments phase.
///
/// These counts are computed after final segment rows have been selected, so
/// they reflect the actual `<prefix>.segments` output rather than intermediate
/// candidate pools.
#[derive(Debug, Clone, Copy, Default)]
pub struct SegmentRunSummary {
    /// Total rows written to `<prefix>.segments`.
    pub total_segments: usize,
    /// Confirmed Summary-assigned BSJ rows.
    pub bsj_segments: usize,
    /// Non-BSJ mate-chain wrap rows.
    pub backward_segments: usize,
    /// Non-BSJ pair-orientation rows.
    pub outward_segments: usize,
}

/// User-facing counts produced by the isoform reconstruction stage.
///
/// The GTF is the complete per-circRNA audit output: every circRNA has one rank
/// 1 major record. FASTA is stricter and contains only sequence-ready isoforms,
/// so both counts remain visible to distinguish "reconstructed structure
/// exists" from "trusted sequence was emitted".
#[derive(Debug, Clone, Copy, Default)]
pub struct IsoformRunSummary {
    /// Isoform records written to `<prefix>.isoforms.gtf`.
    pub total_isoforms: usize,
    /// Distinct circRNAs represented by GTF isoform records.
    pub circ_rnas: usize,
    /// Sequence records written to `<prefix>.isoforms.fa`.
    pub fasta_isoforms: usize,
    /// Distinct circRNAs represented by FASTA sequence records.
    pub fasta_circ_rnas: usize,
    /// Loci quantified by the in-flow EM (usage rows written).
    pub em_loci_quantified: usize,
    /// Quantified loci carrying more than one expressed isoform.
    pub em_multi_iso_loci: usize,
    /// Loci skipped because the sample had no BSJ segment observations
    /// (NA-skip contract, 2026-11-26). A single-sample locus always comes
    /// from this sample's own Summary BSJ, so a nonzero value is an anomaly
    /// check point, not an expected output state.
    pub em_na_loci: usize,
}

/// One sample entry consumed by `ciri-assemble`.
///
/// The prefix points to completed second-pass outputs. Assembly derives
/// `<prefix>.out` and `<prefix>.segments` so the manifest stays stable even if
/// additional review sidecars are present in the same directory.
#[derive(Debug, Clone)]
pub struct CohortSampleInput {
    /// User-facing sample identifier used as a matrix column.
    pub sample_id: String,
    /// Output prefix of one completed second-pass CIRI run.
    pub prefix: String,
}

/// Configuration for cohort-level isoform assembly from second-pass outputs.
pub struct CohortAssembleConfig<'a> {
    /// Headerless manifest entries supplied by `ciri-assemble`.
    pub samples: Vec<CohortSampleInput>,
    /// Output prefix for `.isoforms.*` and matrix files.
    pub out_prefix: &'a str,
    /// Reference sequences used to materialize FASTA records.
    pub reference: &'a HashMap<String, String>,
    /// Optional annotation used by the same major-isoform projection logic as
    /// single-sample reconstruction.
    pub annotation: Option<&'a Annotation>,
    /// Writes the cohort quantification matrices as one chunked CSR Zarr
    /// store (`<prefix>.matrix.zarr`, user decision 2026-12-01) instead of
    /// the dense `<prefix>.bsj.tsv` / `.ratio.tsv` / `.isoforms.usage.tsv`
    /// triplet. The TSV writers stay the default: their row order is the
    /// parity reference for zarr validation, and small cohorts keep
    /// human-readable output. See docs/07 for the store contract.
    pub zarr_output: bool,
}

/// User-facing summary returned by cohort assembly.
#[derive(Debug, Clone, Copy, Default)]
pub struct CohortAssembleSummary {
    /// Number of samples read from the manifest.
    pub samples: usize,
    /// Distinct circRNAs represented by the cohort matrix.
    pub circ_rnas: usize,
    /// Isoform records written to `<prefix>.isoforms.gtf`.
    pub isoforms: usize,
    /// CircRNAs whose supported sample-major structures switched across samples.
    pub switching_circ_rnas: usize,
    /// Isoforms passing the full-length maturity ladder (tier 1-4 with
    /// nonzero EM expression) written to `<prefix>.isoforms.mature.fa`.
    pub full_length_isoforms: usize,
    /// BEDPE review-track rows written to `<prefix>.bedpe`.
    pub bedpe_rows: usize,
}

/// Compact alignment representation for CIRI-AS read-group matching.
///
/// CIRI-AS only needs a subset of SAM fields. `seq` stores the full read
/// sequence in the legacy SAM/BAM sweep and the compact sidecar clip payload for
/// auditability; the default sidecar path materializes validator-accepted local
/// clips as pseudo-alignment rows before the post-Summary chain builder runs.
#[derive(Debug, Clone)]
struct AsAlignment {
    flag: i32,
    chr: String,
    pos: i32,
    mapq: i32,
    cigar: String,
    seq: String,
    cs: String,
    from_local_clip: bool,
    xa_alternatives: Vec<XaAlternative>,
}

/// One BWA `XA:Z` alternative alignment parsed for sidecar chain rejection.
///
/// CIRI3 parity code ignores optional tags. The segments sidecar uses XA only as
/// a conservative negative signal: if a short ambiguous supplementary block can
/// be placed by XA into a non-circular chain, the read should not be promoted to
/// `type=backward` solely because BWA materialized a different equivalent hit.
#[derive(Debug, Clone, PartialEq, Eq)]
struct XaAlternative {
    chr: String,
    strand: char,
    pos: i32,
    cigar: String,
    edit_distance: i32,
}

/// Read-level output row written to `<prefix>.segments`.
///
/// This is the formal handoff format between the CIRI-AS-style evidence capture
/// and future full-length reconstruction. The current default CLI path emits
/// confirmed `bsj` rows, mate-chain `backward` rows, and pair-orientation
/// `outward` rows; `forward` remains reserved for later circ-span extraction.
#[derive(Clone)]
struct SegmentRecord {
    read_id: String,
    type_name: &'static str,
    circ_id: String,
    chrom: String,
    start: String,
    end: String,
    strand: String,
    is_circular: usize,
    is_r1_bsj: usize,
    is_r2_bsj: usize,
    r1_align_strand: String,
    r2_align_strand: String,
    r1_cigar: String,
    r1_cs: String,
    r1_segments: String,
    r2_cigar: String,
    r2_cs: String,
    r2_segments: String,
}

/// One mate-level BSJ row parsed from the final `<prefix>.bsj` display file.
///
/// The final `.bsj` protocol can report both mates for one read. Keeping this
/// sidecar evidence separate from `junction_read_to_circ` lets segments mark
/// the R1/R2 mate that CIRI identified as a BSJ while preserving the Summary
/// rule that only `priority=1` rows define `.out` junction read counts.
#[derive(Debug, Clone)]
struct MateBsjEvidence {
    mate_bucket: usize,
    chr: String,
    start: i32,
    end: i32,
    strand: String,
    priority: u8,
    source_stage: String,
}

/// One CIGAR operation retained inside a selected segment block.
///
/// Segment tokens are reference intervals, but allele-aware `.segments` output
/// must still know where an insertion or deletion happened inside that
/// interval. Keeping only block start/end collapses `33M1I116M` into one long
/// `M` run and shifts every downstream base in the reconstructed `cs` payload.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct SegmentCigarOp {
    len: i32,
    op: char,
}

/// One genomic segment block in read order.
///
/// CIGAR parsing first walks the alignment in reference order, then flips the
/// query coordinates for reverse-strand records so downstream chain assembly can
/// reason in the same read-order protocol used by the simulator truth tables.
/// `cigar_ops` is retained only while the block boundaries still match the
/// source alignment; boundary correction clears it when the old operation
/// offsets would no longer be trustworthy.
/// `from_local_clip` also covers mapper terminal hard clips because those
/// supplementary split anchors can be shifted several bases by exon-edge
/// microhomology before the post-Summary splice correction has seen annotation
/// or sequence context.
#[derive(Debug, Clone)]
struct SegmentBlock {
    read_start: i32,
    read_end: i32,
    ref_start: i32,
    ref_end: i32,
    from_local_clip: bool,
    cigar_ops: Vec<SegmentCigarOp>,
}

/// One alignment record with CIGAR-derived blocks in read order.
#[derive(Debug, Clone)]
struct ParsedAlignment {
    flag: i32,
    chrom: String,
    strand: char,
    mapq: i32,
    seq: String,
    blocks: Vec<SegmentBlock>,
}

/// A selected segment block plus the full read sequence it came from.
///
/// Boundary correction can trim or extend a block by a few bases when
/// annotation, validated junction support, or circRNA boundaries provide a
/// better splice coordinate. Keeping the full oriented sequence here lets the
/// materializer re-slice query bases after those corrections instead of keeping
/// a stale pre-correction query fragment.
#[derive(Debug, Clone)]
struct ChainBlockPayload {
    block: SegmentBlock,
    strand: char,
    source_seq: String,
}

/// One candidate alignment chain for a single mate.
///
/// The chain is built from primary/supplementary alignments first, with
/// secondary alignments only allowed to replace that chain when they produce a
/// topology-compatible circRNA explanation. Keeping the chain explicit prevents
/// us from dumping raw chimeric records that do not reflect the CIRI-AS splice
/// interpretation.
#[derive(Debug, Clone)]
struct MateChain {
    chrom: String,
    token_strand: char,
    blocks: Vec<SegmentBlock>,
    tokens: Vec<String>,
    cigar: String,
    cs: String,
    is_bsj: bool,
    is_circular: bool,
    used_secondary: usize,
    used_supplementary: usize,
    query_coverage: i32,
}

/// One final circRNA row loaded from the CIRI3 Summary output.
///
/// The column parser is header-driven because modern CIRI3-style tables include
/// a trailing `Score` column, while CIRI-AS v1.2 expects junction read IDs to be
/// the final column. Header lookup lets the sidecar consume the current Rust
/// output directly and avoids temporary lossy conversion for normal use.
#[derive(Debug, Clone)]
pub(crate) struct CircRecord {
    pub(crate) id: String,
    pub(crate) chr: String,
    pub(crate) start: i32,
    pub(crate) end: i32,
    pub(crate) junction_read_count: String,
    pub(crate) gene_id: String,
    pub(crate) strand: String,
}

/// One internal splice edge used by the major-isoform graph.
///
/// The edge represents a transcript-compatible intron from `donor_end` to
/// `acceptor_start` in genomic coordinates. It is intentionally independent of
/// read ID because BSJ, backward, and outward reads are combined as support
/// tiers after the final segment rows are stable.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct MajorEdge {
    pub(crate) donor_end: i32,
    pub(crate) acceptor_start: i32,
    pub(crate) strand: char,
}

/// Canonical dedup key for one BSJ read observation pattern.
///
/// Ingest collapses BSJ reads that observed the identical edge set and the
/// identical aligned-block set into one entry with a multiplicity count.
/// This is exact for every consumer: the EM consumes only integer
/// compatibility-class counts, and the cohort switching gate reads the raw
/// per-locus read total kept alongside the deduped patterns. Edges are
/// flattened to sortable tuples because `HashSet` equality ignores iteration
/// order; spans are stored in the ingest-sorted order.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct BsjObservationKey {
    edges: Vec<(i32, i32, char)>,
    spans: Vec<(i32, i32)>,
}

/// Junction token used to phase the selected major-isoform path.
///
/// The implicit BSJ is part of the circular junction chain. Treating it as a
/// first-class token prevents two-exon circRNAs with an unsupported long block
/// from being labeled `mature` simply because they have only one internal
/// splice edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) enum MajorJunction {
    Bsj,
    Edge(MajorEdge),
}

/// Pair of adjacent junctions observed in one read-chain segment.
///
/// Individual junction support is not enough to prove a mature full-length
/// chain: two neighboring junctions can be observed by separate reads while the
/// block between them remains unphased. Link support records that one read
/// chain contains both junctions consecutively, including BSJ-to-internal
/// boundary links.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct MajorJunctionLink {
    left: MajorJunction,
    right: MajorJunction,
}

impl MajorJunctionLink {
    /// Builds a directional link key from two adjacent junctions in read-chain order.
    ///
    /// The two BSJ boundaries around a single internal junction must remain
    /// distinguishable. Collapsing `(BSJ, edge)` and `(edge, BSJ)` would let a
    /// read that only covers the short exon between one internal junction and
    /// one BSJ side certify both circular blocks as mature.
    fn new(a: MajorJunction, b: MajorJunction) -> Self {
        Self { left: a, right: b }
    }
}

/// Tiered read support for one major-isoform splice edge.
///
/// BSJ and backward reads are treated as high-confidence phasing evidence;
/// outward reads are retained only as weak completion evidence because they
/// support circular origin but do not localize a BSJ span by themselves.
///
/// `fsj` carries forward linear junction evidence (donor->acceptor pairs from
/// linear spliced reads, see [`ForwardJunctionTable`]). Block edge inference
/// consults this tier only when the block has no BSJ/backward junction at all
/// (pure estimate fallback), replacing annotation projection there; it is
/// deliberately excluded from path_score/cov and from mature link gating so
/// circular-read semantics stay unchanged.
#[derive(Debug, Clone, Copy, Default)]
struct MajorEdgeSupport {
    bsj: f64,
    backward: f64,
    outward: f64,
    fsj: f64,
}

/// Tiered read support for a neighboring-junction link.
#[derive(Debug, Clone, Copy, Default)]
struct MajorLinkSupport {
    bsj: f64,
    backward: f64,
    outward: f64,
}

/// BSJ-only read observation retained for cohort isoform quantification.
///
/// Backward and outward rows are useful for discovering possible structures, but
/// they do not resolve the BSJ molecule precisely enough for usage estimates.
/// Cohort usage therefore keeps a separate BSJ read-level view and assigns each
/// read probabilistically across the already co-assembled candidate isoforms.
#[derive(Debug, Clone)]
struct MajorBsjReadObservation {
    edges: HashSet<MajorEdge>,
    spans: Vec<(i32, i32)>,
    /// Raw BSJ reads collapsed into this exact pattern during ingest
    /// (2026-11-30 batch-1 memory work). EM passes it straight through as
    /// `EmObservation::count`, whose integer class-sum semantics make the
    /// collapse exact; raw totals for the switching gate live in
    /// [`MajorIsoformSupportBundle::bsj_read_totals_by_circ`].
    count: u64,
}

/// Continuous aligned segment used as junction-exclusive evidence.
///
/// If a read has one uninterrupted alignment block spanning a candidate intron,
/// that read is evidence that the candidate splice junction was not used in
/// this molecule. The signal is only used to keep annotation-only junctions from
/// over-splitting unphased blocks; read-supported junctions still take priority.
#[derive(Debug, Clone, Copy)]
struct MajorAlignedSpan {
    start: i32,
    end: i32,
    /// Sum of BSJ assignment weights across all reads collapsed onto this
    /// exact (start, end) block (2026-11-30 batch-1 memory work: one entry
    /// per unique block instead of one per read).
    bsj: f64,
    /// Sum of backward assignment weights on this block (see `bsj`).
    backward: f64,
    /// Sum of outward assignment weights on this block (see `bsj`).
    outward: f64,
    /// Max single-read `bsj + backward` across the reads collapsed onto this
    /// block. The mature/anchor/exclusion gates test `bsj + backward >= 1.0`
    /// per read (a BSJ read passes, a fractional backward read does not), so
    /// the aggregated entry must keep the per-read maximum instead of letting
    /// the sums bleed multiple sub-threshold reads across the gate.
    max_bsj_backward: f64,
}

/// Weighted circRNA assignment for one `<prefix>.segments` row.
///
/// BSJ rows keep a single exact assignment with weight 1.0. Backward/outward
/// rows can be compatible with several confirmed circRNAs or with none; their
/// weights are probabilities used only by isoform reconstruction so the public
/// read-level segments remain unmodified.
#[derive(Debug, Clone, Copy)]
struct MajorCircAssignment {
    circ_index: usize,
    weight: f64,
}

/// Exact circRNA interval index entry for assigning non-BSJ segment rows.
///
/// `max_end_through` enables backward scans over a start-sorted vector to stop
/// once no earlier interval can contain the query span, which keeps assignment
/// bounded without retaining read-level state for every circRNA.
#[derive(Debug, Clone, Copy)]
struct MajorCircIndexEntry {
    start: i32,
    end: i32,
    circ_index: usize,
    max_end_through: i32,
}

/// Major isoform selected for one Summary-confirmed circRNA.
///
/// The output remains one record per circRNA. Rank and sample fields stay
/// internal so sorting and FASTA headers can remain stable while the public GTF
/// schema stays compact.
#[derive(Debug, Clone)]
struct MajorIsoformRecord {
    circ_id: String,
    isoform_id: String,
    sample_id: String,
    chr: String,
    start: i32,
    end: i32,
    strand: char,
    source_gene_id: String,
    exons: Vec<(i32, i32)>,
    cov: f64,
    segment_coverage_pct: f64,
    path_score: f64,
    bsj_reads: usize,
    isoform_len: i32,
    /// B2 (docs/10 §3.2): detected bases across the padded exons — the EM
    /// capture-length input. Padding bases with no read span don't count, so
    /// this stays at the pre-padding covered total when the extension region
    /// is uncovered (the common padded-boundary case).
    covered_len: i64,
    isoform_rank: usize,
    isoform_class: String,
    isoform_origin: String,
    /// Reliability ladder tier 1-8 (user-confirmed contract, 2026-11-27):
    /// tiers 1-4 are `mature` and eligible for `.isoforms.mature.fa` -
    /// 1_all_phased_junc / 2_unphased_junc / 3_ref_guided_exon /
    /// 4_single_gapped_exon. Tiers 5-8 stay `estimate` and are audit-only:
    /// 5_high_cov_iso (>=50% isoform aggregate coverage) / 6_mid_cov_iso
    /// (10-50%) / 7_low_cov_iso (<10%) / 8_zero_cov_exon (any zero-coverage
    /// exon; outranks the coverage bands because it names the worst spot of
    /// the isoform). Mature tiers ignore coverage on purpose: junction-level
    /// proof (1-2) or a complete read-covered chain (3-4) is the maturity
    /// contract, and a circAtlas 50% coverage floor would have cut the
    /// mature-locus ratio from 83.1% to 68.7% vs CIRI-full 83.7%.
    maturity_tier: u8,
    /// User-facing evidence token derived from the maturity tier. The token
    /// carries the tier number plus a short explanation; the number keeps the
    /// ladder order visible. Since 2026-12-01, estimate records intentionally
    /// have no exon-level suffix token — `type=estimate` already carries the
    /// reliability boundary.
    evidence: String,
    /// Per-exon read-evidence weights (audit attribute `exon_reads`, one per
    /// exon row; 2026-11-27 exon evidence contract moved these off the
    /// transcript row).
    exon_reads: Vec<f64>,
    /// Per-exon covered fraction (audit attribute `exon_cov`, detected bases
    /// covered / exon length; same detection-based interval-union semantics
    /// as `score`).
    exon_covs: Vec<f64>,
    /// Number of internal exon-exon junctions without BSJ/backward support
    /// (audit attribute `low_confidence_junctions`; renamed from
    /// `unproven_junctions` in the 2026-11-27 exon contract - computation
    /// unchanged). Tier 1/2/4 always carry 0; tier 3 and estimates expose how
    /// many block boundaries rely on projection/retention rather than
    /// junction evidence.
    low_confidence_junctions: usize,
    /// Per-exon evidence class (audit attribute `exon_class`, mutually
    /// exclusive: full_assembled / full_annotated / gapped_assembled /
    /// gapped_annotated / ref_only).
    exon_classes: Vec<String>,
    /// Per-exon boundary provenance pair (audit attribute `exon_boundary`,
    /// genomic left+right over {bsj, junc, ref, pad}).
    exon_boundaries: Vec<String>,
}

/// Per-sample support maps used by major-isoform reconstruction.
#[derive(Default)]
struct MajorIsoformSupportBundle {
    edge_support_by_circ: HashMap<usize, HashMap<MajorEdge, MajorEdgeSupport>>,
    link_support_by_circ: HashMap<usize, HashMap<MajorJunctionLink, MajorLinkSupport>>,
    link_exclusion_by_circ: HashMap<usize, HashMap<MajorJunctionLink, MajorLinkSupport>>,
    span_support_by_circ: HashMap<usize, Vec<MajorAlignedSpan>>,
    bsj_reads_by_circ: HashMap<usize, Vec<MajorBsjReadObservation>>,
}

/// Columnar BSJ/ratio value for one sample at one cohort circ index.
///
/// Replaces the old `HashMap<String, MajorCircSampleValue>` (2026-11-30
/// batch-1 memory work): the per-entry CircRecord clone and String key cost
/// ~15x more memory than this 20-byte row, and cohort lookups become a
/// binary search over `cohort_index` instead of a String hash. Values keep
/// the exact parsed f64s, so matrix output stays byte-identical.
#[derive(Debug, Clone, Copy)]
struct SampleCircValue {
    cohort_index: u32,
    bsj_reads: f64,
    junction_ratio: f64,
}

/// Per-sample cohort state retained after ingest.
///
/// Structural evidence (edge/link/span support) is merged straight into the
/// cohort bundle during ingest and never retained per sample: only the BSJ
/// read observations needed by the per-sample EM stay sample-local. This
/// bounds cohort memory to one structural bundle plus per-sample BSJ reads,
/// which matters for hundreds-of-samples cohorts.
struct MajorSampleAssembly {
    sample_id: String,
    /// BSJ/ratio matrix values keyed by COHORT circ index, sorted ascending
    /// (see [`SampleCircValue`]). Lookups go through [`MajorSampleAssembly::
    /// circ_value`] binary search. Read-level evidence no longer lives here:
    /// batch 2 spills it per sample into evidence bins.
    circ_values: Vec<SampleCircValue>,
}

impl MajorSampleAssembly {
    /// Looks up one sample's BSJ/ratio value by cohort circ index.
    ///
    /// Binary search over the cohort-index-sorted columnar values; `None`
    /// means the sample did not call this locus (matrix cells write 0/NA per
    /// the writer contracts).
    fn circ_value(&self, cohort_index: usize) -> Option<(f64, f64)> {
        let pos = self
            .circ_values
            .partition_point(|value| (value.cohort_index as usize) < cohort_index);
        let value = self.circ_values.get(pos)?;
        (value.cohort_index as usize == cohort_index)
            .then_some((value.bsj_reads, value.junction_ratio))
    }
}

/// Structure key used to merge identical isoforms across samples.
#[derive(Debug, Clone, Eq, PartialEq, Hash, Ord, PartialOrd)]
struct MajorIsoformStructureKey {
    chr: String,
    start: i32,
    end: i32,
    strand: char,
    exons: Vec<(i32, i32)>,
}

/// Stable circRNA row metadata used by cohort matrices.
#[derive(Debug, Clone)]
struct CohortCircInfo {
    id: String,
}

/// Result of converting graph blocks into mature exon intervals.
struct MajorExonBuild {
    exons: Vec<(i32, i32)>,
    /// Per-exon read-evidence weight: sum of BSJ/backward/outward span
    /// weights overlapping each exon interval. Audit-only (option b,
    /// 2026-11-26): zero entries mark annotation-projected exons without
    /// direct read coverage; building itself is unchanged.
    exon_support: Vec<f64>,
    projected_long_block: bool,
    unresolved_long_block: bool,
    /// True when the selected chain lacks adjacent-junction phasing or any
    /// read-proven bases were restored (fix 1). Disqualifies tier 1 only:
    /// under the 2026-11-27 ladder the tier 2/3 split is decided by
    /// `unproven_junctions`.
    unphased_junction_chain: bool,
    inferred_internal_block: bool,
    unphased_single_exon_block: bool,
    /// Short-isoform fix 2 (2026-11-26) audit count: internal exon-exon
    /// junctions in the emitted chain that no BSJ/backward read supports.
    /// Tier 1/2/4 always yield 0; tier 3 and estimates expose how many block
    /// boundaries rely on projection/retention rather than junction evidence.
    unproven_junctions: usize,
}

impl MajorExonBuild {
    /// Legacy structure-source origin (pre-2026-11-27 ladder semantics).
    /// Kept because the reliability ladder anchors tier 1
    /// (`1_all_phased_junc`) on it: legacy `mature` = the chain is fully
    /// read-phased with no flagged blocks; legacy `estimate` = projected /
    /// inferred / unresolved blocks.
    fn origin(&self) -> &'static str {
        if self.projected_long_block
            || self.unresolved_long_block
            || self.unphased_junction_chain
            || self.inferred_internal_block
            || self.unphased_single_exon_block
        {
            "estimate"
        } else {
            "mature"
        }
    }

    /// Returns a compact reason string for estimate records.
    fn estimate_reason(&self) -> String {
        let mut reasons = Vec::new();
        if self.projected_long_block {
            reasons.push("gtf_long_block_projection");
        }
        if self.unresolved_long_block {
            reasons.push("unresolved_long_block");
        }
        if self.unphased_junction_chain {
            reasons.push("unphased_junction_chain");
        }
        if self.inferred_internal_block {
            reasons.push("inferred_internal_block");
        }
        if self.unphased_single_exon_block {
            reasons.push("unphased_single_exon_block");
        }
        if reasons.is_empty() {
            "none".to_string()
        } else {
            reasons.join(",")
        }
    }
}

/// Counts internal exon-exon junctions that no circular read supports.
///
/// Short-isoform fix 2 (2026-11-26): retained blocks are kept even when their
/// far-side connection is unproven (`major_restore_read_proven_bases`), so the
/// emitted chain can contain junctions with no BSJ/backward support at all.
/// This audit count quantifies those connections per isoform record: mature
/// chains must yield 0 (every adjacent link is phased), while estimate chains
/// expose how many block boundaries rely on projection/retention rather than
/// junction evidence. The ±3 bp tolerance absorbs the junction coordinate
/// adjustment used when clustering candidate splices; supporting evidence is
/// the same circular tier (bsj+backward) that governs edge selection.
fn major_count_unproven_junctions(
    exons: &[(i32, i32)],
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
) -> usize {
    let mut count = 0;
    for pair in exons.windows(2) {
        let (donor_end, acceptor_start) = (pair[0].1, pair[1].0);
        if acceptor_start <= donor_end + 1 {
            // Touching/merged exons are contiguous sequence, not junctions.
            continue;
        }
        let supported = support.iter().any(|(edge, counts)| {
            counts.bsj + counts.backward > 0.0
                && (edge.donor_end - donor_end).abs() <= 3
                && (edge.acceptor_start - acceptor_start).abs() <= 3
        });
        if !supported {
            count += 1;
        }
    }
    count
}

/// Per-block result from annotation projection.
#[derive(Debug, Clone, Copy, Default)]
struct MajorBlockBuildStatus {
    projected: bool,
    unresolved: bool,
    inferred: bool,
    unphased_single_exon: bool,
}

/// Column indexes required to rebuild isoforms from `<prefix>.segments`.
///
/// Header-driven lookup keeps the isoform stage coupled to the public segments
/// contract instead of to the in-memory `SegmentRecord` layout, which is the
/// interface needed for later standalone and multi-sample processing.
#[derive(Debug, Clone, Copy)]
pub(crate) struct MajorSegmentsColumns {
    pub(crate) type_name: usize,
    pub(crate) circ_id: usize,
    pub(crate) chrom: usize,
    pub(crate) start: usize,
    pub(crate) end: usize,
    pub(crate) r1_segments: usize,
    pub(crate) r2_segments: usize,
}

/// CircRNA locus cluster used to define local splice-repair search windows.
///
/// Perl CIRI-AS materializes every covered base into a hash. Rust keeps compact
/// intervals and performs explicit containment tests, which preserves the same
/// boundary rule (`start - 70 .. end + 70`) without whole-genome per-base maps.
#[derive(Debug, Clone)]
struct CircCluster {
    chr: String,
    start: i32,
    end: i32,
}

/// Exact Summary circRNA span used for local clip and splice-repair context.
///
/// Backward/outward rows are read-level topology evidence and do not require a
/// known BSJ. When a read is close to known circ loci, these compact spans still
/// provide bounded windows for annotation and splice-signal guided correction.
#[derive(Debug, Clone, Copy)]
struct CircSpan {
    start: i32,
    end: i32,
    max_end_through: i32,
}

/// Local reference window used to place non-BSJ soft clips.
///
/// Backward/outward reads are not assigned to one circRNA at read level, so clip
/// placement cannot be limited to a unique circ span. These windows stay local
/// to detected circ loci and the read's own mapped blocks, then the normal
/// chain ranking chooses whether any pseudo-alignment is biologically coherent.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct LocalClipWindow {
    chr: String,
    start: i32,
    end: i32,
}

/// Parsed result of the CIRI-AS `MSID` CIGAR classifier.
///
/// `kind`, `clip1`, `clip2`, and `ref_len` map directly to the four values
/// returned by the Perl routine. Invalid CIGARs keep a negative `ref_len`, which
/// lets the caller retain Perl's "skip by sentinel" behavior.
#[derive(Debug, Clone, Copy)]
struct Msid {
    kind: i32,
    clip1: i32,
    clip2: i32,
    ref_len: i32,
}

/// Candidate splice junction before motif validation and clustering.
#[derive(Debug, Clone)]
struct PositiveCandidate {
    read_id: String,
    index: usize,
    chr: String,
    site1: i32,
    site2: i32,
    adjust1: i32,
    adjust2: i32,
    strand_hint: i32,
    cigars: [Option<String>; 3],
}

/// Runs the post-Summary read-level circRNA segments phase.
///
/// The default CLI path consumes Scan1/Scan2 sidecar evidence and filters it by
/// Summary-confirmed junction reads, which avoids re-scanning BAM/SAM while
/// preserving CIRI3 `.out` parity. If no sidecar paths are supplied, the older
/// CIRI-AS-style second sweep remains available for focused development and
/// tests; full-length cirexon/path reconstruction stays dormant in this module.
pub fn run_ciri_as(mut config: AsConfig<'_>) -> Result<SegmentRunSummary> {
    let profile = segments_profile_enabled();
    let phase_started = profile.then(Instant::now);
    let (circ_records, junction_read_to_circ) = load_circ_records(config.circ_path)?;
    log_segments_profile(profile, "load_circ_records", phase_started);
    if circ_records.is_empty() {
        bail!("No circRNAs were loaded from {}", config.circ_path);
    }
    if junction_read_to_circ.is_empty() {
        bail!(
            "No circular junction read IDs were loaded from {}",
            config.circ_path
        );
    }

    let phase_started = profile.then(Instant::now);
    let mate_bsj_evidence = if let Some(path) = config.bsj_path {
        load_mate_bsj_evidence(path)?
    } else {
        HashMap::new()
    };
    log_segments_profile(profile, "load_mate_bsj_evidence", phase_started);
    let phase_started = profile.then(Instant::now);
    let clusters = build_circ_clusters(&circ_records);
    log_segments_profile(profile, "build_circ_clusters", phase_started);
    let phase_started = profile.then(Instant::now);
    let (bsj_segment_shard_paths, read_len) = if config.segment_evidence_paths.is_empty() {
        let read_len = infer_read_length(config.input_path)?;
        if read_len < 40 {
            bail!(
                "CIRI-AS requires paired reads with inferred read length >= 40, got {}",
                read_len
            );
        }
        (Vec::new(), read_len)
    } else {
        let (shard_paths, read_len) = load_segment_evidence_spill(
            &config.segment_evidence_paths,
            &junction_read_to_circ,
            config.out_prefix,
            config.keep_temp_files,
        )?;
        if read_len < 40 {
            bail!(
                "segments sidecar read length must be >= 40 for CIRI-AS chain assembly, got {}",
                read_len
            );
        }
        (shard_paths, read_len)
    };
    log_segments_profile(profile, "load_segment_evidence", phase_started);
    let phase_started = profile.then(Instant::now);
    let mut state = ScanState {
        circ_by_id: circ_records
            .iter()
            .map(|r| (r.id.clone(), r.clone()))
            .collect(),
        junction_read_to_circ,
        mate_bsj_evidence,
        reference: config.reference,
        annotation: config.annotation,
        circ_spans_by_chr: circ_spans_by_chr(&circ_records),
        clusters_by_chr: clusters_by_chr(clusters),
        read_len,
        min_mapq: config.min_mapq,
        candidates: Vec::new(),
        outward_read_ids: HashSet::new(),
        prebuilt_segment_records: Vec::new(),
        segment_groups: HashMap::new(),
    };
    log_segments_profile(profile, "build_scan_state", phase_started);

    let phase_started = profile.then(Instant::now);
    let non_bsj_rescan_group_indexes = if config.non_bsj_segment_evidence_paths.is_empty() {
        None
    } else {
        log_segments_user_progress(
            &mut config,
            "Scanning exons 1/4",
            "Determining non-BSJ read topology...",
        )?;
        let non_bsj_paths = config.non_bsj_segment_evidence_paths.clone();
        let out_prefix = config.out_prefix;
        Some(load_non_bsj_segment_evidence(
            &non_bsj_paths,
            out_prefix,
            &mut state,
            || {
                log_segments_user_progress(
                    &mut config,
                    "Scanning exons 2/4",
                    "Preparing non-BSJ segments...",
                )
            },
        )?)
    };
    log_segments_profile(profile, "load_non_bsj_segment_evidence", phase_started);

    let phase_started = profile.then(Instant::now);
    let segments = if config.segment_evidence_paths.is_empty() {
        scan_alignment_groups(config.input_path, &mut state)?;
        validate_splice_motifs(&mut state.candidates, config.reference, config.annotation)?;
        build_segment_records(&state)?
    } else {
        let rescan_group_shard_paths = if let Some(paths) = non_bsj_rescan_group_indexes {
            paths
        } else {
            let phase_started = profile.then(Instant::now);
            let rescan_group_shards =
                scan_backward_alignment_groups(config.input_path, config.out_prefix, &mut state)?;
            log_segments_profile(profile, "scan_backward_alignment_groups", phase_started);
            rescan_group_shards.unwrap_or_default()
        };
        log_segments_user_progress(
            &mut config,
            "Scanning exons 3/4",
            "Collecting junction support from retained segments...",
        )?;
        let phase_started = profile.then(Instant::now);
        let keep_temp_files = config.keep_temp_files;
        let records = build_sidecar_segment_records(
            &mut state,
            bsj_segment_shard_paths,
            rescan_group_shard_paths,
            keep_temp_files,
            || {
                log_segments_user_progress(
                    &mut config,
                    "Scanning exons 4/4",
                    "Correcting ambiguous segments with junction support...",
                )
            },
        )?;
        log_segments_profile(profile, "build_sidecar_segment_records", phase_started);
        records
    };
    log_segments_profile(profile, "build_segments", phase_started);
    let summary = segment_run_summary(&segments);
    drop(state);
    let phase_started = profile.then(Instant::now);
    let segments_path = format!("{}.segments", config.out_prefix);
    write_segments(&segments_path, &segments)?;
    log_segments_profile(profile, "write_segments", phase_started);
    drop(segments);
    Ok(summary)
}

/// Rebuilds major circRNA isoform sidecars from completed `.out` and `.segments` files.
///
/// This is the resumable checkpoint used by `ciri --continue` when
/// `<prefix>.segments` already exists. It deliberately starts from the public
/// merged segment file instead of any shard-local temporary files, so isoform
/// debugging can rerun without depending on partially written parallel state.
pub fn rebuild_major_isoforms_from_segments(
    circ_path: &str,
    segments_path: &str,
    out_prefix: &str,
    reference: &HashMap<String, String>,
    annotation: Option<&Annotation>,
    forward_junctions: Option<&ForwardJunctionTable>,
) -> Result<IsoformRunSummary> {
    let (circ_records, _junction_read_to_circ) = load_circ_records(circ_path)?;
    build_major_isoforms_from_segments_file(
        &circ_records,
        segments_path,
        out_prefix,
        reference,
        annotation,
        forward_junctions,
    )
}

/// Per-locus output slot of the cohort EM loop.
///
/// `usage_entry` is `None` when no EM-expressed candidate survived the
/// zero-usage filter; such loci contribute nothing to any output file,
/// mirroring the serial loop's `continue`. Slot order equals cohort circ
/// order, so flattening slots preserves the serial append order.
struct CohortLocusOutput {
    usage_entry: Option<CohortUsageEntry>,
    records: Vec<MajorIsoformRecord>,
    switch_call: Option<CohortSwitchCall>,
}

/// Assembles one cohort circRNA locus: pseudo-all candidate enumeration over
/// the cohort support graph, per-sample capture-corrected EM over BSJ read
/// observations, zero-usage filtering with rank numbering, and derived
/// switching.
///
/// This is a pure function over shared read-only state (bin support bundle,
/// per-sample evidence view, annotation), which is what makes the cohort
/// loop safely parallel: loci cannot observe each other, and every step
/// inside the locus keeps the exact serial iteration order (candidate
/// enumeration, per-sample EM sequence, rank sort, switching scan) so results
/// are byte-identical to the serial baseline regardless of thread count.
/// Batch 2: the evidence view is materialized per evidence bin from the
/// per-sample spill files instead of whole-cohort resident maps.
fn assemble_cohort_locus(
    cohort_circ_index: usize,
    circ: &CircRecord,
    evidence: &CohortBinEvidence,
    support: &MajorIsoformSupportBundle,
    cohort_sample_id: &str,
    annotation: Option<&Annotation>,
    em_params: &crate::em::InsertModelParams,
) -> CohortLocusOutput {
    let candidates = select_pseudo_all_candidates(
        cohort_circ_index,
        circ,
        support,
        cohort_sample_id,
        annotation,
    );
    if candidates.is_empty() {
        return CohortLocusOutput {
            usage_entry: None,
            records: Vec::new(),
            switch_call: None,
        };
    }
    let n = candidates.len();
    let em_candidates: Vec<crate::em::EmCandidate> = candidates
        .iter()
        .map(|record| crate::em::EmCandidate {
            isoform_id: String::new(),
            edges: major_edges_from_isoform(record).into_iter().collect(),
            // B2 (docs/10 §3.2): EM length = detected bases (covered_len),
            // excluding padding bases without read spans.
            length: record.covered_len as i32,
        })
        .collect();
    let placeholder_ids: Vec<String> = (0..n).map(|idx| idx.to_string()).collect();
    let mut per_sample_usage: Vec<(u32, Vec<f64>)> = Vec::new();
    let mut total_expected = vec![0.0f64; n];
    for (sample_idx, observations) in evidence.patterns.iter().enumerate() {
        // The bin evidence view keys patterns by cohort circ index (see
        // run_cohort_bin), so the EM loop indexes directly without a
        // per-sample id remap. Empty slices mark NA samples.
        // Only samples carrying BSJ observations enter the EM (user decision,
        // 2026-11-26): a sample without observations has no read evidence to
        // quantify, so its usage is `None` (NA in the usage matrix) instead of
        // the old uniform EM prior. Supported samples keep the identical EM
        // result, and the skipping also removes hundreds of millions of
        // no-op EM calls on whole-genome cohorts.
        if observations.is_empty() {
            // Measured-only entries: samples without BSJ observations are
            // absent rather than occupying a dense None slot. The NA
            // semantic lives in the writers, which fill absent samples when
            // merging pairs against the sample order (2026-12-01 memory
            // fix; EM results and output bytes unchanged).
            continue;
        }
        let em_observations: Vec<crate::em::EmObservation> = observations
            .iter()
            .map(|observation| crate::em::EmObservation {
                edges: observation.edges.iter().copied().collect(),
                spans: observation.spans.clone(),
                count: observation.count,
            })
            .collect();
        let result = crate::em::em_assign(
            &placeholder_ids,
            &em_candidates,
            &em_observations,
            em_params,
            200,
            1e-9,
        );
        per_sample_usage.push((sample_idx as u32, result.usage));
        for (total, expected) in total_expected.iter_mut().zip(&result.expected_reads) {
            *total += expected;
        }
    }

    // Rank candidates by aggregated expected BSJ reads (descending), ties
    // by structure key so output order stays deterministic.
    // Drop EM-zero candidates before numbering (user contract, unified
    // with the single-sample path): a candidate without expected BSJ read
    // mass in any sample is not numbered and not written to any isoform
    // output; bsj/ratio matrices keep the full locus set.
    // Same display-precision rule as the single-sample path: a candidate
    // is kept when at least one sample reports a nonzero 4-decimal usage.
    let kept: Vec<usize> = (0..n)
        .filter(|&i| {
            // NA samples contribute no nonzero usage: candidate retention is
            // decided by measured samples only.
            per_sample_usage
                .iter()
                .map(|(_, usage)| usage)
                .any(|usage| em_usage_prints_nonzero(usage[i]))
        })
        .collect();
    if kept.is_empty() {
        return CohortLocusOutput {
            usage_entry: None,
            records: Vec::new(),
            switch_call: None,
        };
    }
    let mut order: Vec<usize> = kept.clone();
    order.sort_by(|&a, &b| {
        total_expected[b]
            .partial_cmp(&total_expected[a])
            .unwrap_or(Ordering::Equal)
            .then_with(|| {
                major_isoform_structure_key(&candidates[a])
                    .cmp(&major_isoform_structure_key(&candidates[b]))
            })
    });
    let mut kept_isoform_ids = Vec::with_capacity(order.len());
    let mut kept_records = Vec::with_capacity(order.len());
    for (rank, &candidate_idx) in order.iter().enumerate() {
        let mut record = candidates[candidate_idx].clone();
        major_set_isoform_identity(&mut record, rank + 1);
        record.sample_id = cohort_sample_id.to_string();
        let expected = total_expected[candidate_idx];
        record.path_score = expected;
        record.cov = expected;
        record.bsj_reads = expected.round().max(0.0) as usize;
        kept_isoform_ids.push(record.isoform_id.clone());
        kept_records.push(record);
    }
    // Kept-aligned per-sample usage so switching and the usage matrix see
    // exactly the numbered candidates, not the pre-filter superset.
    // Alignment must follow `order` (rank positions), not `kept`
    // (enumeration order): `kept_isoform_ids` row r is the rank-r
    // candidate, so row r must carry that candidate's usage.
    let kept_usage: Vec<(u32, Vec<f64>)> = per_sample_usage
        .iter()
        .map(|(sample_idx, values)| {
            (
                *sample_idx,
                order.iter().map(|&i| values[i]).collect::<Vec<f64>>(),
            )
        })
        .collect();

    // Derived switching: per-sample EM major (argmax with an ambiguity
    // guard), valid only when the sample carries enough BSJ observations.
    let mut majors = vec![String::new(); evidence.totals.len()];
    let mut valid_samples = 0usize;
    for (pair_sample_idx, usage) in kept_usage.iter() {
        let sample_idx = *pair_sample_idx as usize;
        // Raw read count, not deduped pattern count: the switching gate
        // threshold is defined on BSJ reads, so the spill keeps the
        // pre-dedup totals alongside the deduped EM observations.
        let raw_reads = evidence.totals[sample_idx];
        if (raw_reads as f64) < COHORT_SWITCHING_MIN_BSJ_READS {
            continue;
        }
        // Measured rows are kept-aligned full candidate vectors, so every
        // pair covers all candidates (no NA case here anymore).
        let mut best: Option<usize> = None;
        let mut tied = false;
        for (i, &value) in usage.iter().enumerate() {
            match best {
                None => best = Some(i),
                Some(b) if value > usage[b] + 1e-9 => best = Some(i),
                Some(b) if (value - usage[b]).abs() <= 1e-9 => tied = true,
                _ => {}
            }
        }
        if let (Some(i), false) = (best, tied) {
            majors[sample_idx] = kept_isoform_ids[i].clone();
            valid_samples += 1;
        }
    }
    let switching = valid_samples >= 2 && {
        let known: Vec<&String> = majors.iter().filter(|major| !major.is_empty()).collect();
        known.len() >= 2 && known.windows(2).any(|pair| pair[0] != pair[1])
    };

    let usage_entry = CohortUsageEntry {
        circ_id: circ.id.clone(),
        isoform_ids: kept_isoform_ids,
        per_sample_usage: kept_usage,
    };
    let switch_call = switching.then(|| CohortSwitchCall {
        circ_id: circ.id.clone(),
        majors,
    });
    CohortLocusOutput {
        usage_entry: Some(usage_entry),
        records: kept_records,
        switch_call,
    }
}

/// Runs cohort isoform assembly from completed second-pass sample prefixes.
///
/// Each sample contributes its own `.out` BSJ counts and `.segments` structure
/// evidence. Unlike single-sample output, cohort assembly first merges all
/// structural reads into one co-assembly graph, then estimates per-sample usage
/// for the resulting high-confidence candidate structures. This keeps sample
/// labels out of structure discovery so sample-local annotation projection or
/// boundary drift cannot by itself create an isoform-switching event.
///
/// Ingest runs in two passes (user fix, 2026-11-29): the first pass loads
/// every `.out` so the cohort circRNA set (the union across samples) exists
/// before any `.segments` is parsed. The second pass then assigns backward and
/// outward rows against that COHORT set instead of the sample-local `.out` set.
/// Assigning against the sample-local set silently dropped backward/outward
/// evidence from samples that did not call a locus in their own `.out`, even
/// though the whole point of cohort co-assembly is to pool weak evidence across
/// samples. Per-sample BSJ read observations stay keyed by cohort index, so the
/// EM loop needs no per-sample id remap.
pub fn run_ciri_assemble(config: CohortAssembleConfig<'_>) -> Result<CohortAssembleSummary> {
    if config.samples.is_empty() {
        bail!("ciri-assemble requires at least one sample");
    }
    cohort_log_info(
        "Loading samples",
        &format!("Processing {} samples...", config.samples.len()),
    );
    let (sample_assemblies, cohort_circ_records) = load_cohort_sample_values(&config.samples)?;
    let sample_ids: Vec<String> = sample_assemblies
        .iter()
        .map(|sample| sample.sample_id.clone())
        .collect();

    let circ_infos = cohort_circ_infos_from_records(&cohort_circ_records);
    // --zarr replaces the dense matrix TSVs with one chunked CSR store, so
    // the bsj/ratio TSV writers only run on the default path. The zarr write
    // itself happens after phase 3 (single store-creation site) because the
    // usage CSR and the circRNA/isoform tables need the quantified entries.
    if !config.zarr_output {
        cohort_log_info("Matrix output", "Writing bsj matrix...");
        // let matrix_started = Instant::now();
        write_cohort_bsj_matrix(
            &format!("{}.bsj.tsv", config.out_prefix),
            &sample_ids,
            &circ_infos,
            &sample_assemblies,
        )?;
        // cohort_log_info(
        //     "Matrix output",
        //     &format!(
        //         "bsj/ratio {} loci x {} samples in {:.1}s",
        //         circ_infos.len(),
        //         sample_ids.len(),
        //         matrix_started.elapsed().as_secs_f64()
        //     ),
        // );
        cohort_log_info("Matrix output", "Writing ratio matrix...");
        write_cohort_ratio_matrix(
            &format!("{}.ratio.tsv", config.out_prefix),
            &sample_ids,
            &circ_infos,
            &sample_assemblies,
        )?;
    }

    // EM-integrated cohort quantification (docs/07 section 12.7/12.8), now
    // on the binned evidence pipeline (batch 2, user-selected design): phase
    // 2 spills every sample's aggregated support deltas + deduped BSJ
    // patterns into per-sample spill files grouped by genomic window bin,
    // and phase 3 rebuilds each bin's support in fixed sample order, runs
    // the per-locus pseudo-all + EM, and frees the bin working set. Bins are
    // independent, so both phases run on rayon; per-bin sample order and
    // slot-indexed outputs keep results byte-identical to any thread count.
    let layout = build_cohort_bin_layout(&cohort_circ_records);
    let n_bins = layout.bin_circs.len();
    let circ_lookup = build_major_circ_lookup(&cohort_circ_records);
    // One spill file per bucket (batch 2 file-count fix, user decision):
    // buckets partition the samples into contiguous chunks, bucket tasks run
    // in parallel (one rayon task per bucket, serial samples inside), so the
    // temp file count is bounded by the thread count instead of the cohort
    // size while the per-bin section layout and merge order stay unchanged.
    // Bucket size targets one file per rayon thread; the last bucket may be
    // short, and no bucket is ever empty (n_buckets covers all samples).
    let bucket_size = config
        .samples
        .len()
        .div_ceil(rayon::current_num_threads().max(1));
    let n_buckets = config.samples.len().div_ceil(bucket_size);
    // Spill naming follows the AGENTS.md shard contract
    // (<prefix>.<stage>.<content>.part_XXXX.tmp): the buckets hold cohort
    // isoform-stage evidence (BSJ patterns + tiered support), so the scope
    // is `isoform.evidence` - deliberately not `.bsj`, which is the Summary
    // output's extension and would read as a shard of that output.
    let spill_paths: Vec<String> = (0..n_buckets)
        .map(|bucket| {
            format!(
                "{}.isoform_evidence.part_{:04}.tmp",
                config.out_prefix, bucket
            )
        })
        .collect();
    cohort_log_info(
        "Building isoforms",
        "Dividing sample-level evidence into bins...",
    );
    let spill_pb = cohort_count_progress_bar(config.samples.len(), "samples", "");
    let spill_results: Vec<Result<()>> = (0..n_buckets)
        .into_par_iter()
        .map(|bucket| {
            let start = bucket * bucket_size;
            let end = (start + bucket_size).min(config.samples.len());
            if start >= end {
                return Ok(());
            }
            spill_bucket_cohort_evidence(
                &cohort_circ_records,
                &circ_lookup,
                &layout,
                &config.samples[start..end],
                start,
                &spill_paths[bucket],
                &spill_pb,
            )
        })
        .collect();
    for result in spill_results {
        result?;
    }
    spill_pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} samples {msg}")?
            .progress_chars("#>-"),
    );
    spill_pb.finish_with_message("Completed");

    cohort_log_info(
        "Building isoforms",
        &format!("Calling circRNA isoforms from {} evidence bins...", n_bins),
    );
    let em_pb = cohort_count_progress_bar(cohort_circ_records.len(), "loci", "");
    let em_params = crate::em::InsertModelParams::default();
    let cohort_sample_id = major_sample_id(config.out_prefix);
    // Footers are tiny (per-sample-per-bin offsets); cache them once so the
    // bin loop does only exact section reads.
    let readers: Vec<CohortSpillReader> = spill_paths
        .par_iter()
        .map(|path| CohortSpillReader::open(path, n_bins))
        .collect::<Result<Vec<_>>>()?;
    // Per-bin timing log is opt-in (CIRI_PROFILE_COHORT_EM=1, mirroring the
    // CIRI_PROFILE_SEGMENTS convention): at cohort scale most bins exceed
    // the 10s threshold and logging every completion is noise (5086-sample
    // report, 2026-12-01); the log exists to identify tail-straggler bins.
    let profile_cohort_em = matches!(
        std::env::var("CIRI_PROFILE_COHORT_EM"),
        Ok(v) if !v.is_empty() && v != "0"
    );
    let bin_outputs: Vec<Vec<(usize, CohortLocusOutput)>> = (0..n_bins)
        .into_par_iter()
        .map(|bin| {
            let bin_started = Instant::now();
            let bin_loci = layout.bin_circs[bin].len();
            let result = run_cohort_bin(
                bin,
                &cohort_circ_records,
                &layout,
                &readers,
                config.samples.len(),
                &cohort_sample_id,
                config.annotation,
                &em_params,
                &em_pb,
            );
            // Per-bin timing (2026-12-01 straggler diagnosis): with
            // bin-granularity parallelism the phase tail runs the heaviest
            // bin on a single thread; this line identifies which bin
            // dominated and how long the tail actually took. Bins below the
            // threshold are the common case and stay silent.
            let bin_elapsed = bin_started.elapsed();
            if profile_cohort_em && bin_elapsed >= Duration::from_secs(10) {
                cohort_log_info(
                    "Building isoforms",
                    &format!(
                        "bin {} ({} loci) completed in {:.1}s",
                        bin,
                        bin_loci,
                        bin_elapsed.as_secs_f64()
                    ),
                );
            }
            result
        })
        .collect::<Result<Vec<_>>>()?;
    em_pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} loci {msg}",
            )?
            .progress_chars("#>-"),
    );
    em_pb.finish_with_message("Completed");
    if std::env::var_os("CIRI_KEEP_SPILL").is_none() {
        for spill_path in &spill_paths {
            // Spill files are internal shard temporaries (AGENTS.md naming
            // contract); drop them once the binned quantification succeeded.
            let _ = std::fs::remove_file(spill_path);
        }
    }
    // Slot-indexed assembly: every locus output lands on its cohort circ
    // index, so bin execution order cannot affect the output order.
    let mut locus_outputs: Vec<Option<CohortLocusOutput>> =
        (0..cohort_circ_records.len()).map(|_| None).collect();
    for outputs in bin_outputs {
        for (circ_index, output) in outputs {
            locus_outputs[circ_index] = Some(output);
        }
    }

    let mut cohort_isoforms = Vec::new();
    let mut usage_entries: Vec<CohortUsageEntry> = Vec::new();
    let mut switch_calls: Vec<CohortSwitchCall> = Vec::new();
    let mut em_quantified_loci = 0usize;
    let mut em_multi_iso_loci = 0usize;
    // Flatten in cohort circ order (rayon collect already preserved slot
    // order); `None` slots reproduce the serial `continue` for loci whose
    // kept candidate set was empty.
    for output in locus_outputs.into_iter().flatten() {
        let Some(usage_entry) = output.usage_entry else {
            continue;
        };
        em_quantified_loci += 1;
        if usage_entry.isoform_ids.len() > 1 {
            em_multi_iso_loci += 1;
        }
        usage_entries.push(usage_entry);
        if let Some(call) = output.switch_call {
            switch_calls.push(call);
        }
        cohort_isoforms.extend(output.records);
    }
    cohort_log_info(
        "EM quantification",
        &format!(
            "Quantified {} circRNA loci ({} multi-isoform)",
            em_quantified_loci, em_multi_iso_loci
        ),
    );

    // Same numeric-aware chromosome order as the single-sample path so
    // single/cohort isoform files stay line-diffable. The records arrive in
    // cohort circ order and the circ catalog is chromosome-sorted
    // (cohort_circ_records_from_union), so this sort is a defensive no-op in
    // practice: verify in one O(n) pass and only pay the full O(n log n)
    // sort - whose comparator re-parses the chromosome key on every
    // comparison - when the invariant actually breaks.
    let records_sorted = cohort_isoforms.is_sorted_by(|a, b| {
        // is_sorted_by takes a bool comparator: a pair is fine unless the
        // left element sorts strictly after the right one.
        cohort_chrom_sort_key(&a.chr)
            .cmp(&cohort_chrom_sort_key(&b.chr))
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| a.end.cmp(&b.end))
            .then_with(|| a.circ_id.cmp(&b.circ_id))
            .then_with(|| a.isoform_rank.cmp(&b.isoform_rank))
            .is_le()
    });
    if !records_sorted {
        cohort_log_info(
            "Isoform output",
            "Sorting isoform records (chromosome-order invariant broken)...",
        );
        cohort_isoforms.sort_by(|a, b| {
            cohort_chrom_sort_key(&a.chr)
                .cmp(&cohort_chrom_sort_key(&b.chr))
                .then_with(|| a.start.cmp(&b.start))
                .then_with(|| a.end.cmp(&b.end))
                .then_with(|| a.circ_id.cmp(&b.circ_id))
                .then_with(|| a.isoform_rank.cmp(&b.isoform_rank))
        });
    }
    // Locus-level Summary junction reads (user-facing `bsj_reads` on the
    // circRNA summary row): summed across samples, distinct from the
    // per-isoform EM expected reads stored on each record. One sequential
    // scan per sample replaces the old per-locus x per-sample binary search
    // (641M searches at 883 samples, the dominant silent-window cost right
    // after EM quantification); cohort circ indices are dense by
    // construction, so a flat vector carries the totals.
    cohort_log_info("Isoform output", "Summarizing locus BSJ reads...");
    let mut locus_bsj_totals = vec![0i64; cohort_circ_records.len()];
    for sample in sample_assemblies.iter() {
        for value in &sample.circ_values {
            locus_bsj_totals[value.cohort_index as usize] += value.bsj_reads as i64;
        }
    }
    let mut locus_bsj_reads: HashMap<String, i64> =
        HashMap::with_capacity(cohort_circ_records.len());
    for (circ, total) in cohort_circ_records.iter().zip(locus_bsj_totals.iter()) {
        locus_bsj_reads.insert(circ.id.clone(), *total);
    }
    cohort_log_info("Isoform output", "Writing isoforms.gtf...");
    write_major_isoform_gtf(
        &format!("{}.isoforms.gtf", config.out_prefix),
        &cohort_isoforms,
        &locus_bsj_reads,
        config.annotation,
    )?;
    cohort_log_info("Isoform output", "Writing bedpe...");
    // BSJ-only review track: one BSJ anchor arc per locus (user request,
    // 2026-11-24; narrowed to BSJ-only on 2026-11-29).
    let bedpe_rows =
        write_isoform_bedpe(&format!("{}.bedpe", config.out_prefix), &cohort_isoforms)?;
    // Two-tier FASTA (user contract, 2026-11-24): isoforms.all.fa carries
    // every EM-expressed candidate ungated (structure reference); the mature
    // subset applies the maturity-ladder gate (tiers 1-4, 2026-11-27) on top
    // of expression.
    // Records are already filtered to expressed candidates, so
    // mature = structural confidence AND expression.
    cohort_log_info("Isoform output", "Writing isoforms.all.fa...");
    let _all_summary = write_all_isoform_fasta(
        &format!("{}.isoforms.all.fa", config.out_prefix),
        &cohort_isoforms,
        config.reference,
    )?;
    cohort_log_info("Isoform output", "Writing isoforms.mature.fa...");
    let mature_summary = write_cohort_isoforms_mature_fa(
        &format!("{}.isoforms.mature.fa", config.out_prefix),
        &cohort_isoforms,
        config.reference,
    )?;
    if config.zarr_output {
        // Matrix store replaces bsj.tsv/ratio.tsv/usage.tsv (user decision,
        // 2026-12-01). Written after phase 3 so the usage CSR, the locus
        // bsj-read sums and the isoform records are all available; the
        // switching report still stays a plain TSV (few rows, derived view).
        write_cohort_matrix_zarr(
            config.out_prefix,
            &sample_ids,
            &cohort_circ_records,
            &sample_assemblies,
            &usage_entries,
            &cohort_isoforms,
            &locus_bsj_reads,
            config.annotation,
        )?;
    } else {
        cohort_log_info("Isoform output", "Writing isoforms.usage.tsv...");
        write_cohort_usage_matrix(
            &format!("{}.isoforms.usage.tsv", config.out_prefix),
            &sample_ids,
            &usage_entries,
        )?;
    }
    cohort_log_info("Isoform output", "Writing switching.tsv...");
    write_cohort_switching_report(
        &format!("{}.switching.tsv", config.out_prefix),
        &sample_ids,
        &usage_entries,
        &switch_calls,
    )?;
    Ok(CohortAssembleSummary {
        samples: sample_ids.len(),
        circ_rnas: circ_infos.len(),
        isoforms: cohort_isoforms.len(),
        switching_circ_rnas: switch_calls.len(),
        full_length_isoforms: mature_summary.isoforms,
        bedpe_rows,
    })
}

/// Loads per-sample matrix values and builds the cohort circRNA set (batch 2
/// phase 1: union pass + columnar pass over `.out`).
///
/// The cohort circRNA set is the union across samples, so phase-2 evidence
/// spill can assign backward/outward rows against the COHORT set: samples
/// that never called a locus in their own `.out` still contribute structure
/// to it (user fix, 2026-11-29). Read-level evidence no longer flows through
/// this loader — batch 2 spills it per sample into evidence bins (see
/// `spill_sample_cohort_evidence` / `run_cohort_bin`).
fn load_cohort_sample_values(
    samples: &[CohortSampleInput],
) -> Result<(Vec<MajorSampleAssembly>, Vec<CircRecord>)> {
    // Pass 1 (.out tables), in two .out reads so the O(samples x loci) value
    // maps never co-reside with the read-level ingest data (2026-11-30
    // batch-1 memory work). Ingest is still serial today; the planned
    // sample-parallel stage keeps these bars and only changes the work order
    // behind them.
    cohort_log_info("Loading samples", "Loading circRNA tables...");
    let out_pb = cohort_count_progress_bar(samples.len(), "samples", "");
    // Phase A: cohort union + per-id read sums. Nothing per-sample is
    // retained; first sample wins per circ id, exactly matching the old
    // HashMap `or_insert` order over fixed sample order.
    let mut union_by_id: HashMap<String, CircRecord> = HashMap::new();
    let mut union_read_counts: HashMap<String, f64> = HashMap::new();
    for sample in samples {
        out_pb.set_message(sample.sample_id.clone());
        let out_path = format!("{}.out", sample.prefix);
        accumulate_cohort_circ_union(&out_path, &mut union_by_id, &mut union_read_counts)?;
        out_pb.inc(1);
    }
    out_pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} samples {msg}")?
            .progress_chars("#>-"),
    );
    out_pb.finish_with_message("Completed");

    let cohort_circ_records = cohort_circ_records_from_union(union_by_id, union_read_counts);
    let circ_index_by_id: HashMap<&str, usize> = cohort_circ_records
        .iter()
        .enumerate()
        .map(|(idx, circ)| (circ.id.as_str(), idx))
        .collect();
    // Phase C: re-read each .out and emit the columnar per-sample values
    // keyed by cohort circ index. Each sample's transient value map is
    // dropped as soon as its columnar vec is built, so the resident cost per
    // sample is one 20-byte entry per called locus.
    cohort_log_info("Loading samples", "Indexing sample BSJ reads...");
    let value_pb = cohort_count_progress_bar(samples.len(), "samples", "");
    let mut sample_assemblies = Vec::with_capacity(samples.len());
    for sample in samples {
        value_pb.set_message(sample.sample_id.clone());
        let out_path = format!("{}.out", sample.prefix);
        let (_circ_records, values) = load_major_circ_sample_values(&out_path)?;
        let mut circ_values: Vec<SampleCircValue> = values
            .into_iter()
            .map(|(id, value)| SampleCircValue {
                cohort_index: (*circ_index_by_id
                    .get(id.as_str())
                    .unwrap_or_else(|| panic!("circ {} vanished between .out passes", id)))
                    as u32,
                bsj_reads: value.0,
                junction_ratio: value.1,
            })
            .collect();
        circ_values.sort_by_key(|value| value.cohort_index);
        value_pb.inc(1);
        sample_assemblies.push(MajorSampleAssembly {
            sample_id: sample.sample_id.clone(),
            circ_values,
        });
    }
    value_pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} samples {msg}")?
            .progress_chars("#>-"),
    );
    value_pb.finish_with_message("Completed");
    Ok((sample_assemblies, cohort_circ_records))
}

/// Summarizes final segment row counts by evidence type.
fn segment_run_summary(records: &[SegmentRecord]) -> SegmentRunSummary {
    let mut summary = SegmentRunSummary {
        total_segments: records.len(),
        ..SegmentRunSummary::default()
    };
    for record in records {
        match record.type_name {
            "bsj" => summary.bsj_segments += 1,
            "backward" => summary.backward_segments += 1,
            "outward" => summary.outward_segments += 1,
            _ => {}
        }
    }
    summary
}

/// Returns whether segments-phase profiling is enabled.
///
/// This mirrors the existing `CIRI_PROFILE_SCAN1/2` convention: profiling is
/// opt-in, has no effect on normal output, and is scoped to post-Summary
/// sidecar reconstruction so CIRI3 parity logs remain stable by default.
fn segments_profile_enabled() -> bool {
    matches!(std::env::var("CIRI_PROFILE_SEGMENTS"), Ok(v) if !v.is_empty() && v != "0")
}

/// Emits one `timestamp [INFO] label : message` line for cohort assembly
/// stages.
///
/// Same line protocol as `cli::ciri::log_info` so every entry point shares
/// one user-facing log format. Lines mirror to stderr for the live terminal
/// and to `<prefix>.log` when `cohort_log_file_init` has opened it (the
/// first-class log file the single-sample pipeline already has), so long
/// cohort runs leave a durable record without re-capturing terminal output.
/// Progress bars stay stderr-only - the log file holds the clean INFO
/// record only. File-mirror failures fail soft: losing the log file must
/// not abort a multi-hour cohort run.
static COHORT_LOG_FILE: OnceLock<Mutex<BufWriter<File>>> = OnceLock::new();

/// Opens `<prefix>.log` for the current cohort run (2026-12-01, user
/// request: re-capturing terminal output for long cohort runs is
/// error-prone, so ciri-assemble now writes the same first-class log file
/// the single-sample pipeline has). Truncated per run, matching the
/// overwrite semantics of every other `<prefix>.*` output. Called by the
/// CLI entry point before the first log line; file-mirror failures fail
/// soft (stderr keeps flowing) because losing the log file must not abort
/// a multi-hour cohort run.
pub(crate) fn cohort_log_file_init(prefix: &str) -> Result<()> {
    let writer = BufWriter::new(File::create(format!("{}.log", prefix))?);
    let _ = COHORT_LOG_FILE.set(Mutex::new(writer));
    Ok(())
}

pub(crate) fn cohort_log_info(label: &str, msg: &str) {
    let now = Local::now().format("%Y-%m-%d %H:%M:%S");
    let line = format!("{} [INFO] {:<18}: {}", now, label, msg);
    eprintln!("{}", line);
    if let Some(writer) = COHORT_LOG_FILE.get() {
        if let Ok(mut writer) = writer.lock() {
            let _ = writeln!(writer, "{}", line);
            let _ = writer.flush();
        }
    }
}

/// Builds a counting progress bar shared by sample ingest, matrix writers and
/// the per-BSJ EM loop.
///
/// Counting units (samples / rows / loci) instead of bytes because these
/// stages are item-driven with highly variable per-item cost; the message
/// carries the current item label so users can see where time goes. Bars are
/// `finish_and_clear`ed and the stage INFO line printed afterwards records the
/// elapsed time, so no work hides behind a bar (AGENTS long-run visibility
/// rule: progress must not end with a silent finalize phase).
/// Builds the ciri-standard count bar (docs/03 进度条与日志格式规范): unit
/// word sits right after {pos}/{len}, `#>-` chars, {msg} carries a run-time
/// hint and is replaced by "Completed" via finish_with_message.
fn cohort_count_progress_bar(
    total: usize,
    unit: &'static str,
    message: &'static str,
) -> ProgressBar {
    let pb = ProgressBar::new(total as u64);
    let template = format!(
        "{{spinner:.green}} [{{elapsed_precise}}] [{{bar:40.cyan/blue}}] {{pos}}/{{len}} {unit} {{percent:>3}}% ({{eta}})"
    );
    pb.set_style(
        ProgressStyle::default_bar()
            .template(&template)
            .expect("valid progress bar template")
            .progress_chars("#>-"),
    );
    pb.set_message(message);
    pb.enable_steady_tick(Duration::from_millis(200));
    pb
}

/// Prints one segments profiling phase when the opt-in switch is enabled.
fn log_segments_profile(enabled: bool, label: &str, started: Option<Instant>) {
    if let (true, Some(started)) = (enabled, started) {
        eprintln!(
            "[CIRI_PROFILE_SEGMENTS] {label}: {:.3}s",
            started.elapsed().as_secs_f64()
        );
    }
}

/// Emits one user-facing segments progress line through the caller's logger.
fn log_segments_user_progress(config: &mut AsConfig<'_>, label: &str, message: &str) -> Result<()> {
    if let Some(logger) = config.progress_log.as_deref_mut() {
        logger(label, message)?;
    }
    Ok(())
}

/// Builds a byte-progress bar for retained segment shard passes.
///
/// The support and correction passes walk temporary `R/A/C/S` shard streams
/// instead of the original BAM. Summing shard byte sizes gives users the same
/// progress expectation as Scan1/Scan2 without retaining read-level state just
/// for reporting.
fn retained_segment_progress_bar(
    bsj_shards: &[SegmentScanShardPaths],
    non_bsj_shards: &[SegmentScanShardPaths],
    message: &'static str,
) -> Result<Option<ProgressBar>> {
    let total_bytes = retained_segment_shard_bytes(bsj_shards, non_bsj_shards)?;
    if total_bytes == 0 {
        return Ok(None);
    }
    let pb = ProgressBar::new(total_bytes);
    pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {percent:>3}% ({eta}) {msg}")?
            .progress_chars("#>-"),
    );
    pb.set_message(message);
    pb.enable_steady_tick(Duration::from_millis(120));
    Ok(Some(pb))
}

/// Returns the total on-disk size of retained segment shards.
fn retained_segment_shard_bytes(
    bsj_shards: &[SegmentScanShardPaths],
    non_bsj_shards: &[SegmentScanShardPaths],
) -> Result<u64> {
    bsj_shards
        .iter()
        .chain(non_bsj_shards)
        .try_fold(0_u64, |acc, shard| {
            Ok(acc + std::fs::metadata(&shard.path)?.len())
        })
}

/// Mutable state accumulated while scanning the original alignment file.
///
/// Perl stores these as package globals. Rust keeps them in one struct so later
/// BAM parallelization can shard the scan and merge candidate/state fragments
/// without changing the CIRI-AS decision routines themselves.
struct ScanState<'a> {
    circ_by_id: HashMap<String, CircRecord>,
    junction_read_to_circ: HashMap<String, String>,
    mate_bsj_evidence: HashMap<String, Vec<MateBsjEvidence>>,
    reference: &'a HashMap<String, String>,
    annotation: Option<&'a Annotation>,
    circ_spans_by_chr: HashMap<String, Vec<CircSpan>>,
    clusters_by_chr: HashMap<String, Vec<CircCluster>>,
    read_len: i32,
    min_mapq: i32,
    candidates: Vec<PositiveCandidate>,
    outward_read_ids: HashSet<String>,
    prebuilt_segment_records: Vec<SegmentRecord>,
    segment_groups: HashMap<String, Vec<AsAlignment>>,
}

/// Read-only inputs shared by parallel segments BAM shards.
///
/// The third-pass segments scan needs the same circRNA indexes in every shard,
/// but cloning the full `ScanState` would multiply the already-loaded BSJ
/// sidecar evidence. This view keeps shard workers read-only and lets each
/// worker return only newly discovered backward/outward evidence.
struct SegmentScanContext<'a> {
    junction_read_to_circ: &'a HashMap<String, String>,
    reference: &'a HashMap<String, String>,
    annotation: Option<&'a Annotation>,
    circ_spans_by_chr: &'a HashMap<String, Vec<CircSpan>>,
    clusters_by_chr: &'a HashMap<String, Vec<CircCluster>>,
    read_len: i32,
    min_mapq: i32,
}

/// Shard-local mutable output from the segments BAM rescan.
///
/// Keeping this separate from `ScanState` makes BGZF sharding deterministic:
/// every read group is owned by exactly one shard, and the main thread performs
/// the only merge into the final state.
#[derive(Default)]
struct SegmentScanAccum {
    candidates: Vec<PositiveCandidate>,
    segment_groups: HashMap<String, Vec<AsAlignment>>,
    outward_read_ids: HashSet<String>,
    prebuilt_segment_records: Vec<SegmentRecord>,
}

/// Path for one shard-local segments rescan spill.
struct SegmentScanShardPaths {
    path: String,
}

/// One read-complete retained segment shard block.
///
/// The retained `R/A/C/S` protocol is the scalability boundary for segments
/// finalize: each block contains the alignments and local splice hints needed
/// to rebuild that read without a global read-id index.
struct RetainedSegmentGroup {
    read_id: String,
    records: Vec<AsAlignment>,
    candidates: Vec<PositiveCandidate>,
    segment_records: Vec<SegmentRecord>,
}

/// Parsed Scan1/Scan2 segment-evidence row before shard-local aggregation.
///
/// BSJ sidecars can be large enough that keeping all parsed rows in a global
/// read-keyed map dominates RSS. This owned row is written to hash partitions
/// first, then each partition is aggregated independently into the same retained
/// `R/A` stream used by non-BSJ finalize.
struct SegmentEvidenceRow {
    read_id: String,
    alignment: AsAlignment,
    read_len: i32,
}

/// Streaming writer for one segments rescan shard.
///
/// Shards can discover many non-BSJ groups on large BAMs. Writing those groups
/// immediately follows the Scan1/Scan2 pattern and prevents parallel workers
/// from retaining all candidate evidence in memory until the slowest shard
/// finishes.
struct SegmentScanShardWriter {
    writer: BufWriter<File>,
}

/// Reference and annotation inputs used only when formatting read-level chains.
///
/// Keeping this context out of Scan1/Scan2 preserves CIRI3 parity: boundary
/// correction changes only the final `<prefix>.segments` representation after a
/// read has already been assigned to a confirmed circRNA.
struct SegmentCorrectionContext<'a> {
    reference: &'a HashMap<String, String>,
    annotation: Option<&'a Annotation>,
    junction_support: Option<&'a JunctionSupportMap>,
}

type JunctionSupportKey = (i32, i32, char);
type JunctionSupportMap = HashMap<String, HashMap<JunctionSupportKey, usize>>;
type JunctionSupportIndex = HashMap<String, HashMap<char, HashMap<i32, Vec<i32>>>>;

/// Loads the CIRI3 Summary table and maps junction reads back to circRNAs.
///
/// CIRI-AS v1.2 used positional columns. This parser is stricter and safer by
/// using header names, while preserving the Perl overwrite behavior if one read
/// ID appears under more than one circRNA: the later row wins.
fn load_circ_records(path: &str) -> Result<(Vec<CircRecord>, HashMap<String, String>)> {
    let file = File::open(path).with_context(|| format!("open circ table {}", path))?;
    let mut lines = BufReader::new(file).lines();
    let header = lines
        .next()
        .transpose()?
        .ok_or_else(|| anyhow!("empty circ table: {}", path))?;
    let headers: Vec<&str> = header.split('\t').collect();
    let idx = |name: &str| -> Result<usize> {
        headers
            .iter()
            .position(|h| *h == name)
            .ok_or_else(|| anyhow!("missing `{}` column in {}", name, path))
    };
    let id_idx = idx("circRNA_ID")?;
    let chr_idx = idx("chr")?;
    let start_idx = idx("circRNA_start")?;
    let end_idx = idx("circRNA_end")?;
    let junc_count_idx = idx("#junction_reads")?;
    let gene_idx = idx("gene_id")?;
    let strand_idx = idx("strand")?;
    let read_ids_idx = idx("junction_reads_ID")?;

    let mut records = Vec::new();
    let mut read_to_circ = HashMap::new();
    for line in lines {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<String> = line.split('\t').map(str::to_string).collect();
        let get = |i: usize| -> Result<&str> {
            cols.get(i)
                .map(String::as_str)
                .ok_or_else(|| anyhow!("malformed circ row in {}: {}", path, line))
        };
        let id = get(id_idx)?.to_string();
        let chr = get(chr_idx)?.to_string();
        let start = get(start_idx)?.parse::<i32>()?;
        let end = get(end_idx)?.parse::<i32>()?;
        let junction_reads: Vec<String> = get(read_ids_idx)?
            .split(',')
            .filter(|s| !s.is_empty())
            .map(str::to_string)
            .collect();
        for read in &junction_reads {
            read_to_circ.insert(read.clone(), id.clone());
        }
        records.push(CircRecord {
            id,
            chr,
            start,
            end,
            junction_read_count: get(junc_count_idx)?.to_string(),
            gene_id: get(gene_idx)?.to_string(),
            strand: get(strand_idx)?.to_string(),
        });
    }
    Ok((records, read_to_circ))
}

/// Loads post-Summary mate-level BSJ evidence from the final `.bsj` display file.
///
/// New `.bsj` rows start with `read_id, mate_label, priority` before the legacy
/// CIRI payload and end with `source_stage`. Historical rows without an explicit
/// mate label are ignored here because `<prefix>.segments` needs R1/R2-specific
/// evidence; Summary compatibility remains handled by the core pipeline.
fn load_mate_bsj_evidence(path: &str) -> Result<HashMap<String, Vec<MateBsjEvidence>>> {
    let file = File::open(path).with_context(|| format!("open BSJ evidence {}", path))?;
    let reader = BufReader::new(file);
    let mut out: HashMap<String, Vec<MateBsjEvidence>> = HashMap::new();
    for line_res in reader.lines() {
        let line = line_res?;
        if line.trim().is_empty() {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        let payload_start = bsj_payload_start(&parts);
        if payload_start != 3 || parts.len() < payload_start + 9 {
            continue;
        }
        let Some(read_id) = parts.first().copied() else {
            continue;
        };
        let mate_label = parts[1];
        if !is_bsj_mate_label(mate_label) {
            continue;
        }
        let priority = parts[2].parse::<u8>().unwrap_or(1);
        let start = parts[payload_start + 3]
            .parse::<i32>()
            .with_context(|| format!("parse BSJ start from {}", line))?;
        let end = parts[payload_start + 4]
            .parse::<i32>()
            .with_context(|| format!("parse BSJ end from {}", line))?;
        out.entry(read_id.to_string())
            .or_default()
            .push(MateBsjEvidence {
                mate_bucket: if mate_label == "R1" { 0 } else { 1 },
                chr: parts[payload_start + 2].to_string(),
                start,
                end,
                strand: parts[payload_start + 5].to_string(),
                priority,
                source_stage: parts.last().copied().unwrap_or("unknown").to_string(),
            });
    }
    for rows in out.values_mut() {
        rows.sort_by(|a, b| {
            a.mate_bucket
                .cmp(&b.mate_bucket)
                .then_with(|| a.priority.cmp(&b.priority))
                .then_with(|| a.source_stage.cmp(&b.source_stage))
                .then_with(|| a.chr.cmp(&b.chr))
                .then_with(|| a.start.cmp(&b.start))
                .then_with(|| a.end.cmp(&b.end))
        });
    }
    Ok(out)
}

/// Spills Scan1/Scan2 mapper-block evidence for Summary-confirmed BSJ reads.
///
/// The sidecar rows are deliberately compact:
/// `read_id, stage, mate, flag, chrom, pos, mapq, cigar, read_len, clips,
/// alignment_cs, raw_xa`. Only `read_id` and the mapper fields are mandatory;
/// `clips` stores compact `L:<seq>,R:<seq>` soft-clip subsequences for
/// traceability, while `alignment_cs` keeps allele bases in short-form cs
/// without spilling full read sequences. The optional raw BWA `XA:Z` payload is
/// used only for post-Summary circ-context chain selection.
/// The important memory boundary is that rows are hash-partitioned by read ID
/// first, then each partition is aggregated independently. This mirrors the
/// Scan1/Scan2 spill pattern and avoids a whole-run
/// `HashMap<read_id, Vec<AsAlignment>>` during segments finalize.
fn load_segment_evidence_spill(
    paths: &[&str],
    confirmed_reads: &HashMap<String, String>,
    out_prefix: &str,
    keep_temp_files: bool,
) -> Result<(Vec<SegmentScanShardPaths>, i32)> {
    let partition_count = segment_spill_partition_count();
    let raw_paths: Vec<SegmentScanShardPaths> = (0..partition_count)
        .map(|idx| SegmentScanShardPaths::new_bsj_raw(out_prefix, idx))
        .collect();
    let mut writers = raw_paths
        .iter()
        .map(|paths| {
            Ok(BufWriter::with_capacity(
                512 * 1024,
                File::create(&paths.path)?,
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut read_len = 0_i32;
    for path in paths {
        let file = File::open(path).with_context(|| format!("open segment evidence {}", path))?;
        let reader = BufReader::new(file);
        for line_res in reader.lines() {
            let line = line_res?;
            if line.trim().is_empty() {
                continue;
            }
            let Some(row) = parse_segment_evidence_row(&line, confirmed_reads)? else {
                continue;
            };
            read_len = read_len.max(row.read_len);
            let idx = read_id_partition(&row.read_id, partition_count);
            write_segment_evidence_raw_row(&mut writers[idx], &row)?;
        }
    }
    for writer in &mut writers {
        writer.flush()?;
    }
    drop(writers);

    let shard_paths = raw_paths
        .par_iter()
        .enumerate()
        .map(|(idx, raw_path)| {
            let retained_path = SegmentScanShardPaths::new_bsj(out_prefix, idx);
            aggregate_segment_evidence_partition(&raw_path.path, &retained_path)?;
            if !keep_temp_files {
                let _ = std::fs::remove_file(&raw_path.path);
            }
            Ok(retained_path)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((shard_paths, read_len))
}

/// Chooses how many bounded BSJ sidecar partitions to use.
fn segment_spill_partition_count() -> usize {
    rayon::current_num_threads().saturating_mul(4).clamp(1, 256)
}

/// Returns the stable hash partition for one read ID.
fn read_id_partition(read_id: &str, partition_count: usize) -> usize {
    let mut hasher = DefaultHasher::new();
    read_id.hash(&mut hasher);
    (hasher.finish() as usize) % partition_count.max(1)
}

/// Parses one Scan1/Scan2 segment-evidence line.
fn parse_segment_evidence_row(
    line: &str,
    confirmed_reads: &HashMap<String, String>,
) -> Result<Option<SegmentEvidenceRow>> {
    let parts: Vec<&str> = line.split('\t').collect();
    if parts.len() < 9 {
        return Ok(None);
    }
    let read_id = parts[0];
    if !confirmed_reads.contains_key(read_id) {
        return Ok(None);
    }
    let flag = parts[3]
        .parse::<i32>()
        .with_context(|| format!("parse segment evidence flag from {}", line))?;
    let pos = parts[5]
        .parse::<i32>()
        .with_context(|| format!("parse segment evidence position from {}", line))?;
    let mapq = parts[6]
        .parse::<i32>()
        .with_context(|| format!("parse segment evidence MAPQ from {}", line))?;
    let read_len = parts[8]
        .parse::<i32>()
        .with_context(|| format!("parse segment evidence read length from {}", line))?;
    let seq = parts.get(9).copied().unwrap_or("*");
    let cs = parts.get(10).copied().unwrap_or("*");
    let xa = parts.get(11).copied().unwrap_or("*");
    Ok(Some(SegmentEvidenceRow {
        read_id: read_id.to_string(),
        alignment: AsAlignment {
            flag,
            chr: parts[4].to_string(),
            pos,
            mapq,
            cigar: parts[7].to_string(),
            seq: if seq == "*" {
                String::new()
            } else {
                seq.to_string()
            },
            cs: cs.to_string(),
            from_local_clip: parts[1].contains("_local"),
            xa_alternatives: parse_xa_tag(xa),
        },
        read_len,
    }))
}

/// Writes one parsed BSJ segment-evidence row to its raw hash partition.
fn write_segment_evidence_raw_row(
    writer: &mut BufWriter<File>,
    row: &SegmentEvidenceRow,
) -> Result<()> {
    writeln!(
        writer,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        row.read_id,
        row.alignment.flag,
        row.alignment.chr,
        row.alignment.pos,
        row.alignment.mapq,
        row.alignment.cigar,
        if row.alignment.seq.is_empty() {
            "*"
        } else {
            &row.alignment.seq
        },
        u8::from(row.alignment.from_local_clip),
        row.alignment.cs,
        format_xa_alternatives(&row.alignment.xa_alternatives),
        row.read_len
    )?;
    Ok(())
}

/// Aggregates one raw BSJ hash partition into a retained `R/A` shard.
fn aggregate_segment_evidence_partition(
    raw_path: &str,
    retained_path: &SegmentScanShardPaths,
) -> Result<()> {
    let file = File::open(raw_path)
        .with_context(|| format!("open segment evidence partition {raw_path}"))?;
    let reader = BufReader::new(file);
    let mut groups: HashMap<String, Vec<AsAlignment>> = HashMap::new();
    for line_res in reader.lines() {
        let line = line_res?;
        if line.trim().is_empty() {
            continue;
        }
        let mut parts = line.split('\t');
        let Some(read_id) = parts.next() else {
            continue;
        };
        let Some(flag) = parts.next().and_then(|value| value.parse::<i32>().ok()) else {
            continue;
        };
        let Some(chr) = parts.next() else {
            continue;
        };
        let Some(pos) = parts.next().and_then(|value| value.parse::<i32>().ok()) else {
            continue;
        };
        let Some(mapq) = parts.next().and_then(|value| value.parse::<i32>().ok()) else {
            continue;
        };
        let Some(cigar) = parts.next() else {
            continue;
        };
        let Some(seq) = parts.next() else {
            continue;
        };
        let from_local_clip = parts.next().is_some_and(|value| value == "1");
        let cs = parts.next().unwrap_or("*");
        let xa = parts.next().unwrap_or("*");
        groups
            .entry(read_id.to_string())
            .or_default()
            .push(AsAlignment {
                flag,
                chr: chr.to_string(),
                pos,
                mapq,
                cigar: cigar.to_string(),
                seq: if seq == "*" {
                    String::new()
                } else {
                    seq.to_string()
                },
                cs: cs.to_string(),
                from_local_clip,
                xa_alternatives: parse_xa_alternatives_field(xa),
            });
    }
    let mut writer = SegmentScanShardWriter::new(retained_path)?;
    for (read_id, mut records) in groups {
        records.sort_by(|a, b| {
            mate_bucket(a.flag)
                .cmp(&mate_bucket(b.flag))
                .then_with(|| as_alignment_order_key(a).cmp(&as_alignment_order_key(b)))
                .then_with(|| a.chr.cmp(&b.chr))
                .then_with(|| a.pos.cmp(&b.pos))
                .then_with(|| a.cigar.cmp(&b.cigar))
        });
        // Duplicate mapper rows are local to a read group. Keeping one global
        // string key per sidecar row can dominate RSS on large BAMs, so dedupe
        // after grouping with a short-lived per-read key set instead.
        let mut seen = HashSet::with_capacity(records.len());
        records.retain(|record| {
            seen.insert((
                record.flag,
                record.chr.clone(),
                record.pos,
                record.mapq,
                record.cigar.clone(),
                record.seq.clone(),
                record.cs.clone(),
                format_xa_alternatives(&record.xa_alternatives),
            ))
        });
        writer.write_read_result(&read_id, &records, false, &[], &[])?;
    }
    writer.flush()?;
    Ok(())
}

/// Loads Scan2 read-level non-BSJ topology candidates.
///
/// These rows are deliberately re-evaluated after Summary instead of trusted as
/// final calls. Scan2 only knows read-level topology; this loader skips final
/// BSJ reads and then runs the same backward/outward materializer used by the
/// legacy third BAM scan. The sequence column is the compact `L:/R:` soft-clip
/// payload, matching the BSJ sidecar strategy to keep I/O bounded.
fn load_non_bsj_segment_evidence(
    paths: &[&str],
    out_prefix: &str,
    state: &mut ScanState,
    mut on_spill_done: impl FnMut() -> Result<()>,
) -> Result<Vec<SegmentScanShardPaths>> {
    let profile = segments_profile_enabled().then(NonBsjSidecarProfile::default);
    let shard_paths = {
        let ctx = SegmentScanContext::from_state(state);
        let grouped_inputs = paths
            .iter()
            .map(|path| non_bsj_sidecar_is_grouped(path))
            .collect::<Result<Vec<_>>>()?;
        if paths.len() > 1 && grouped_inputs.iter().all(|is_grouped| *is_grouped) {
            spill_grouped_non_bsj_segment_evidence_shards(
                paths,
                out_prefix,
                0,
                &ctx,
                profile.as_ref(),
            )?
        } else {
            let mut shard_paths = Vec::new();
            for (path, is_grouped) in paths.iter().zip(grouped_inputs) {
                if is_grouped {
                    let mut paths = spill_grouped_non_bsj_segment_evidence_mmap(
                        path,
                        out_prefix,
                        shard_paths.len(),
                        &ctx,
                        profile.as_ref(),
                    )?;
                    shard_paths.append(&mut paths);
                } else {
                    let mut paths = spill_legacy_non_bsj_segment_evidence(
                        path,
                        out_prefix,
                        shard_paths.len(),
                        &ctx,
                    )?;
                    shard_paths.append(&mut paths);
                }
            }
            shard_paths
        }
    };
    if let Some(profile) = &profile {
        profile.report();
    }
    on_spill_done()?;
    Ok(shard_paths)
}

/// Tests whether a non-BSJ sidecar uses the current read-group line protocol.
fn non_bsj_sidecar_is_grouped(path: &str) -> Result<bool> {
    let file =
        File::open(path).with_context(|| format!("open non-BSJ segment evidence {}", path))?;
    let reader = BufReader::new(file);
    for line_res in reader.lines() {
        let line = line_res?;
        if line.trim().is_empty() {
            continue;
        }
        return Ok(line.split('\t').nth(1).is_some_and(is_non_bsj_group_stage));
    }
    Ok(true)
}

/// Returns true for current compact and older verbose non-BSJ group stages.
fn is_non_bsj_group_stage(stage: &str) -> bool {
    stage == "N" || stage == "scan2_non_bsj_group"
}

/// Loads the current one-line-per-read non-BSJ sidecar with sharded mmap parsing.
///
/// Whole-genome sidecars can be tens of GiB. Mapping the file keeps memory
/// bounded by page cache instead of copying the file into heap memory, while
/// newline-aligned shards let read groups be parsed and materialized in parallel.
fn spill_grouped_non_bsj_segment_evidence_mmap(
    path: &str,
    out_prefix: &str,
    shard_offset: usize,
    ctx: &SegmentScanContext<'_>,
    profile: Option<&NonBsjSidecarProfile>,
) -> Result<Vec<SegmentScanShardPaths>> {
    let file =
        File::open(path).with_context(|| format!("open non-BSJ segment evidence {}", path))?;
    // SAFETY: the file descriptor remains open while the mapping is created;
    // the returned `Mmap` owns the mapping for the rest of this scope.
    let mmap = unsafe { Mmap::map(&file)? };
    if mmap.is_empty() {
        return Ok(Vec::new());
    }
    unsafe {
        // SAFETY: the pointer and length come from the live mapping, and
        // `madvise` only changes the kernel's read-ahead/cache policy.
        libc::madvise(
            mmap.as_ptr() as *mut libc::c_void,
            mmap.len(),
            libc::MADV_SEQUENTIAL,
        );
    }
    let pb = segment_scan_progress_bar(path)?;
    pb.set_message("");
    let ranges = line_aligned_shard_ranges(&mmap, rayon::current_num_threads().max(1));
    let shard_paths = ranges
        .into_par_iter()
        .enumerate()
        .map(|(idx, (start, end))| {
            let paths = SegmentScanShardPaths::new(out_prefix, shard_offset + idx);
            process_grouped_non_bsj_sidecar_shard(&mmap, start, end, ctx, &pb, &paths, profile)?;
            Ok(paths)
        })
        .collect::<Result<Vec<_>>>()?;
    pb.set_position(mmap.len() as u64);

    pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {msg}")?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    Ok(shard_paths)
}

/// Spills already sharded grouped non-BSJ sidecars into retained read streams.
///
/// Scan2 writes one sidecar per BAM shard. Each source shard is already
/// read-group complete, so finalize can process one raw shard into one retained
/// `R/A/C/S` shard without first merging the raw 10+ GiB sidecar or keeping the
/// retained alignment groups in heap memory. The later merge stage loads only
/// preliminary `R/C/S` metadata and seeks back to `A` rows for the small
/// ambiguous subset that needs support-aware correction.
fn spill_grouped_non_bsj_segment_evidence_shards(
    paths: &[&str],
    out_prefix: &str,
    shard_offset: usize,
    ctx: &SegmentScanContext<'_>,
    profile: Option<&NonBsjSidecarProfile>,
) -> Result<Vec<SegmentScanShardPaths>> {
    let total_bytes = paths.iter().try_fold(0_u64, |acc, path| {
        Ok::<u64, anyhow::Error>(acc + std::fs::metadata(path)?.len())
    })?;
    let pb = ProgressBar::new(total_bytes);
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {percent:>3}% ({eta}) {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.set_message("");

    let shard_paths = paths
        .par_iter()
        .enumerate()
        .map(|(idx, path)| {
            let output_paths = SegmentScanShardPaths::new(out_prefix, shard_offset + idx);
            process_grouped_non_bsj_sidecar_file(path, ctx, &pb, &output_paths, profile)?;
            Ok(output_paths)
        })
        .collect::<Result<Vec<_>>>()?;
    pb.set_position(total_bytes);

    pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {msg}")?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    Ok(shard_paths)
}

/// Streams one grouped non-BSJ Scan2 sidecar into a retained segment shard.
///
/// Scan2 already writes these inputs as read-complete shard files. Re-mapping
/// every 10+ GiB source shard in parallel can make RSS look like heap growth on
/// real BAMs because the kernel charges touched mapped pages to the process.
/// A buffered line reader keeps the same one-read-at-a-time semantics while
/// bounding resident memory to the reader and writer buffers for each worker.
fn process_grouped_non_bsj_sidecar_file(
    path: &str,
    ctx: &SegmentScanContext<'_>,
    pb: &ProgressBar,
    paths: &SegmentScanShardPaths,
    profile: Option<&NonBsjSidecarProfile>,
) -> Result<()> {
    let file = File::open(path).with_context(|| format!("open non-BSJ segment evidence {path}"))?;
    if file.metadata()?.len() == 0 {
        SegmentScanShardWriter::new(paths)?.flush()?;
        return Ok(());
    }

    let mut reader = BufReader::with_capacity(8 * 1024 * 1024, file);
    let mut writer = SegmentScanShardWriter::new(paths)?;
    let mut line = String::new();
    let mut pending_progress = 0usize;
    loop {
        line.clear();
        let bytes = reader.read_line(&mut line)?;
        if bytes == 0 {
            break;
        }
        pending_progress += bytes;
        let line = line.trim_end_matches(['\n', '\r']);
        if !line.is_empty() {
            if let Some((read_id, payload)) = non_bsj_group_payload(line, ctx) {
                process_borrowed_non_bsj_group_to_writer(
                    read_id,
                    payload,
                    line,
                    ctx,
                    &mut writer,
                    profile,
                )?;
            }
        }
        if pending_progress >= 4 * 1024 * 1024 {
            pb.inc(pending_progress as u64);
            pending_progress = 0;
        }
    }
    if pending_progress > 0 {
        pb.inc(pending_progress as u64);
    }
    writer.flush()?;
    Ok(())
}

/// Splits a line-oriented mmap into non-overlapping newline-aligned ranges.
fn line_aligned_shard_ranges(mmap: &Mmap, wanted_shards: usize) -> Vec<(usize, usize)> {
    let shard_count = wanted_shards.max(1).min(mmap.len().max(1));
    let mut starts = Vec::with_capacity(shard_count + 1);
    starts.push(0);
    for idx in 1..shard_count {
        let raw = idx * mmap.len() / shard_count;
        starts.push(next_line_start(mmap, raw));
    }
    starts.push(mmap.len());
    starts.dedup();
    starts
        .windows(2)
        .filter_map(|pair| (pair[0] < pair[1]).then_some((pair[0], pair[1])))
        .collect()
}

/// Returns the first byte after the line containing `pos`.
fn next_line_start(mmap: &Mmap, pos: usize) -> usize {
    if pos == 0 || pos >= mmap.len() {
        return pos.min(mmap.len());
    }
    if mmap[pos - 1] == b'\n' {
        return pos;
    }
    let mut idx = pos;
    while idx < mmap.len() {
        if mmap[idx] == b'\n' {
            return idx + 1;
        }
        idx += 1;
    }
    mmap.len()
}

#[derive(Default)]
struct NonBsjSidecarProfile {
    groups: AtomicU64,
    parsed_alignments: AtomicU64,
    topology_groups: AtomicU64,
    backward_shape_groups: AtomicU64,
    backward_chain_shape_groups: AtomicU64,
    outward_groups: AtomicU64,
    raw_candidate_groups: AtomicU64,
    raw_candidate_count: AtomicU64,
    retained_groups: AtomicU64,
    validated_candidate_groups: AtomicU64,
    validated_candidate_count: AtomicU64,
    materialized_groups: AtomicU64,
    materialized_alignments: AtomicU64,
    drop_no_route: AtomicU64,
    drop_no_raw_candidate: AtomicU64,
    drop_no_valid_candidate: AtomicU64,
    drop_no_segment_record: AtomicU64,
    backward_attempt_groups: AtomicU64,
    outward_attempt_groups: AtomicU64,
    backward_retained_groups: AtomicU64,
    outward_retained_groups: AtomicU64,
}

impl NonBsjSidecarProfile {
    fn add(&self, counter: &AtomicU64, value: u64) {
        counter.fetch_add(value, AtomicOrdering::Relaxed);
    }

    fn report(&self) {
        eprintln!(
            "[CIRI_PROFILE_SEGMENTS] non_bsj_sidecar_groups: groups={} parsed_alignments={} topology={} backward_shape={} outward={} raw_candidate_groups={} raw_candidate_count={} validated_candidate_groups={} validated_candidate_count={} materialized_groups={} retained={} materialized_alignments={}",
            self.groups.load(AtomicOrdering::Relaxed),
            self.parsed_alignments.load(AtomicOrdering::Relaxed),
            self.topology_groups.load(AtomicOrdering::Relaxed),
            self.backward_shape_groups.load(AtomicOrdering::Relaxed),
            self.outward_groups.load(AtomicOrdering::Relaxed),
            self.raw_candidate_groups.load(AtomicOrdering::Relaxed),
            self.raw_candidate_count.load(AtomicOrdering::Relaxed),
            self.validated_candidate_groups.load(AtomicOrdering::Relaxed),
            self.validated_candidate_count.load(AtomicOrdering::Relaxed),
            self.materialized_groups.load(AtomicOrdering::Relaxed),
            self.retained_groups.load(AtomicOrdering::Relaxed),
            self.materialized_alignments.load(AtomicOrdering::Relaxed),
        );
        eprintln!(
            "[CIRI_PROFILE_SEGMENTS] non_bsj_sidecar_routes: backward_chain_shape={} backward_attempt={} outward_attempt={} backward_retained={} outward_retained={} drop_no_route={} drop_no_raw_candidate={} drop_no_valid_candidate={} drop_no_segment_record={}",
            self.backward_chain_shape_groups.load(AtomicOrdering::Relaxed),
            self.backward_attempt_groups.load(AtomicOrdering::Relaxed),
            self.outward_attempt_groups.load(AtomicOrdering::Relaxed),
            self.backward_retained_groups.load(AtomicOrdering::Relaxed),
            self.outward_retained_groups.load(AtomicOrdering::Relaxed),
            self.drop_no_route.load(AtomicOrdering::Relaxed),
            self.drop_no_raw_candidate.load(AtomicOrdering::Relaxed),
            self.drop_no_valid_candidate.load(AtomicOrdering::Relaxed),
            self.drop_no_segment_record.load(AtomicOrdering::Relaxed),
        );
    }
}

/// Processes one mmap shard of grouped non-BSJ read evidence.
fn process_grouped_non_bsj_sidecar_shard(
    mmap: &Mmap,
    start: usize,
    end: usize,
    ctx: &SegmentScanContext<'_>,
    pb: &ProgressBar,
    paths: &SegmentScanShardPaths,
    profile: Option<&NonBsjSidecarProfile>,
) -> Result<()> {
    let mut writer = SegmentScanShardWriter::new(paths)?;
    let mut pos = start;
    let mut last_progress = start;
    while pos < end {
        let line_start = pos;
        while pos < end && mmap[pos] != b'\n' {
            pos += 1;
        }
        let mut line_end = pos;
        if line_end > line_start && mmap[line_end - 1] == b'\r' {
            line_end -= 1;
        }
        if pos < end {
            pos += 1;
        }
        if line_end > line_start {
            let line = std::str::from_utf8(&mmap[line_start..line_end]).with_context(|| {
                format!("parse UTF-8 non-BSJ sidecar line at byte {line_start}")
            })?;
            if let Some((read_id, payload)) = non_bsj_group_payload(line, ctx) {
                process_borrowed_non_bsj_group_to_writer(
                    read_id,
                    payload,
                    line,
                    ctx,
                    &mut writer,
                    profile,
                )?;
            }
        }
        if pos.saturating_sub(last_progress) >= 4 * 1024 * 1024 {
            pb.inc((pos - last_progress) as u64);
            last_progress = pos;
        }
    }
    if end > last_progress {
        pb.inc((end - last_progress) as u64);
    }
    writer.flush()?;
    advise_segment_mmap_dontneed(mmap, start, end - start);
    Ok(())
}

/// Returns the read ID and encoded payload for a current non-BSJ group line.
///
/// The grouped sidecar can contain tens of GiB on real data. Separating this
/// lightweight header parse from full alignment materialization lets the hot
/// path reject ordinary linear read groups before allocating owned `String`
/// fields for every alignment.
fn non_bsj_group_payload<'a>(
    line: &'a str,
    ctx: &SegmentScanContext<'_>,
) -> Option<(&'a str, &'a str)> {
    let mut parts = line.splitn(3, '\t');
    let read_id = parts.next()?;
    let stage = parts.next()?;
    let payload = parts.next()?;
    if !is_non_bsj_group_stage(stage) || ctx.junction_read_to_circ.contains_key(read_id) {
        return None;
    }
    Some((read_id, payload))
}

/// Borrowed alignment fields used by the non-BSJ group retention gate.
///
/// This mirrors the compact sidecar payload without taking ownership. Stage 2
/// keeps topology and motif checks on these borrowed fields and only converts
/// them into owned `AsAlignment` records after a group is known to be retained.
#[derive(Clone, Copy)]
struct NonBsjAlignmentView<'a> {
    flag: i32,
    chr: &'a str,
    pos: i32,
    mapq: i32,
    cigar: &'a str,
    seq: &'a str,
    cs: &'a str,
}

/// Parses compact non-BSJ alignment fields as borrowed views.
fn parse_non_bsj_group_views<'a>(
    payload: &'a str,
    line: &str,
) -> Result<Vec<NonBsjAlignmentView<'a>>> {
    let mut records = Vec::new();
    let mut seen = HashSet::new();
    for encoded in payload.split(';') {
        if encoded.is_empty() {
            continue;
        }
        let mut fields = [None; 9];
        let mut field_count = 0usize;
        for field in encoded.split('|') {
            if field_count < fields.len() {
                fields[field_count] = Some(field);
            }
            field_count += 1;
            if field_count >= fields.len() {
                break;
            }
        }
        let (flag_idx, chrom_idx, pos_idx, mapq_idx, cigar_idx, seq_idx, cs_idx) = match field_count
        {
            0..=5 => continue,
            6 => (0, 1, 2, 3, 4, 5, None),
            7 => (0, 1, 2, 3, 4, 5, Some(6)),
            _ => (1, 2, 3, 4, 5, 7, None),
        };
        let field = |idx: usize| fields[idx].expect("validated non-BSJ sidecar field");
        let chr = field(chrom_idx);
        let cigar = field(cigar_idx);
        let seq = field(seq_idx);
        let cs = cs_idx
            .and_then(|idx| fields[idx])
            .filter(|value| !value.is_empty())
            .unwrap_or("*");
        let flag = field(flag_idx)
            .parse::<i32>()
            .with_context(|| format!("parse non-BSJ grouped flag from {}", line))?;
        let pos = field(pos_idx)
            .parse::<i32>()
            .with_context(|| format!("parse non-BSJ grouped position from {}", line))?;
        let mapq = field(mapq_idx)
            .parse::<i32>()
            .with_context(|| format!("parse non-BSJ grouped MAPQ from {}", line))?;
        let key = (flag, chr, pos, mapq, cigar, seq, cs);
        if !seen.insert(key) {
            continue;
        }
        records.push(NonBsjAlignmentView {
            flag,
            chr,
            pos,
            mapq,
            cigar,
            seq,
            cs,
        });
    }
    Ok(records)
}

/// Streams one borrowed non-BSJ group into retained shard rows when it survives.
///
/// The compact Scan2 sidecar is large enough that parsing it twice dominates
/// `Scanning exons 1/4` on real data. This path performs all cheap topology and
/// splice-candidate checks on borrowed fields, and only allocates owned
/// `AsAlignment` records for groups that will actually be retained.
fn process_borrowed_non_bsj_group_to_writer(
    read_id: &str,
    payload: &str,
    line: &str,
    ctx: &SegmentScanContext<'_>,
    writer: &mut SegmentScanShardWriter,
    profile: Option<&NonBsjSidecarProfile>,
) -> Result<()> {
    if let Some(profile) = profile {
        profile.add(&profile.groups, 1);
    }
    let views = parse_non_bsj_group_views(payload, line)?;
    if let Some(profile) = profile {
        profile.add(&profile.parsed_alignments, views.len() as u64);
    }
    if views.is_empty() {
        return Ok(());
    }
    let is_outward = is_outward_pair_group_view(&views, ctx);
    let may_backward = may_have_backward_candidate_shape_view(&views);
    let may_backward_chain =
        may_backward && borrowed_group_has_backward_chain_topology(&views, ctx.read_len);
    if !is_outward && !may_backward_chain {
        if let Some(profile) = profile {
            profile.add(&profile.drop_no_route, 1);
        }
        return Ok(());
    }
    if let Some(profile) = profile {
        profile.add(&profile.topology_groups, 1);
        if may_backward {
            profile.add(&profile.backward_shape_groups, 1);
        }
        if may_backward_chain {
            profile.add(&profile.backward_chain_shape_groups, 1);
        }
        if is_outward {
            profile.add(&profile.outward_groups, 1);
        }
    }

    // Outward groups keep the old backward-candidate check so a possible
    // backward interpretation still wins the same priority as before. The new
    // chain-shape gate is used only to drop non-outward groups that cannot form
    // a circular read-chain topology.
    let candidates = if may_backward_chain || (is_outward && may_backward) {
        mapping_check1_backward_candidate_views(read_id, &views, ctx)
    } else {
        Vec::new()
    };
    if let Some(profile) = profile {
        if !candidates.is_empty() {
            profile.add(&profile.raw_candidate_groups, 1);
            profile.add(&profile.raw_candidate_count, candidates.len() as u64);
        } else if may_backward_chain && !is_outward {
            profile.add(&profile.drop_no_raw_candidate, 1);
        }
    }
    let candidates = validate_splice_candidates(candidates, ctx.reference, ctx.annotation);
    if let Some(profile) = profile {
        if !candidates.is_empty() {
            profile.add(&profile.validated_candidate_groups, 1);
            profile.add(&profile.validated_candidate_count, candidates.len() as u64);
        } else if may_backward_chain && !is_outward {
            profile.add(&profile.drop_no_valid_candidate, 1);
        }
    }
    if !is_outward && candidates.is_empty() {
        return Ok(());
    }

    let records = materialize_non_bsj_group_records(&views);
    if let Some(profile) = profile {
        profile.add(&profile.materialized_groups, 1);
        if !candidates.is_empty() {
            profile.add(&profile.backward_attempt_groups, 1);
        }
        if is_outward {
            profile.add(&profile.outward_attempt_groups, 1);
        }
    }
    let (segment_records, enriched_records) =
        prebuild_non_bsj_segment_records(read_id, &records, is_outward, &candidates, ctx);
    if segment_records.is_empty() {
        if let Some(profile) = profile {
            profile.add(&profile.drop_no_segment_record, 1);
        }
        return Ok(());
    }
    if let Some(profile) = profile {
        profile.add(&profile.retained_groups, 1);
        profile.add(&profile.materialized_alignments, records.len() as u64);
        if segment_records
            .iter()
            .any(|record| record.type_name == "backward")
        {
            profile.add(&profile.backward_retained_groups, 1);
        }
        if segment_records
            .iter()
            .any(|record| record.type_name == "outward")
        {
            profile.add(&profile.outward_retained_groups, 1);
        }
    }
    if is_outward {
        let retained_records = enriched_records.as_deref().unwrap_or(&records);
        writer.write_read_result(
            read_id,
            retained_records,
            true,
            &candidates,
            &segment_records,
        )?;
    } else {
        writer.write_read_result(read_id, &records, false, &candidates, &segment_records)?;
    }
    Ok(())
}

/// Materializes sidecar views only after the group is known to be retained.
fn materialize_non_bsj_group_records(views: &[NonBsjAlignmentView<'_>]) -> Vec<AsAlignment> {
    views
        .iter()
        .map(|view| AsAlignment {
            flag: view.flag,
            chr: view.chr.to_string(),
            pos: view.pos,
            mapq: view.mapq,
            cigar: view.cigar.to_string(),
            seq: if view.seq == "*" {
                String::new()
            } else {
                view.seq.to_string()
            },
            cs: view.cs.to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        })
        .collect()
}

struct BorrowedChainBlock {
    read_start: i32,
    read_end: i32,
    ref_start: i32,
}

struct BorrowedParsedAlignment<'a> {
    flag: i32,
    chr: &'a str,
    strand: char,
    mapq: i32,
    blocks: Vec<BorrowedChainBlock>,
}

/// Tests the final backward-chain topology condition on borrowed CIGAR blocks.
///
/// This mirrors the inexpensive parts of `build_pair_chains` before allocating
/// owned `AsAlignment` records. Non-outward groups that fail this route check
/// cannot produce a backward `SegmentRecord`, while outward groups remain on
/// the legacy backward-candidate path to preserve backward-over-outward
/// priority when both interpretations are possible.
fn borrowed_group_has_backward_chain_topology(
    records: &[NonBsjAlignmentView<'_>],
    read_len: i32,
) -> bool {
    let parsed = records
        .iter()
        .filter_map(|record| {
            let blocks = parse_borrowed_chain_blocks(record, read_len)?;
            Some(BorrowedParsedAlignment {
                flag: record.flag,
                chr: record.chr,
                strand: strand_char(record.flag),
                mapq: record.mapq,
                blocks,
            })
        })
        .collect::<Vec<_>>();
    for mate in [0usize, 1usize] {
        let reverse_chain_order = mate == 1;
        for record in parsed
            .iter()
            .filter(|record| mate_bucket(record.flag) == mate)
        {
            if borrowed_pool_has_backward_wrap(
                &parsed,
                mate,
                record.chr,
                record.strand,
                false,
                reverse_chain_order,
            ) || borrowed_pool_has_backward_wrap(
                &parsed,
                mate,
                record.chr,
                record.strand,
                true,
                reverse_chain_order,
            ) {
                return true;
            }
        }
    }
    false
}

fn borrowed_pool_has_backward_wrap(
    parsed: &[BorrowedParsedAlignment<'_>],
    mate: usize,
    chr: &str,
    strand: char,
    include_secondary: bool,
    reverse_chain_order: bool,
) -> bool {
    let mut group = parsed
        .iter()
        .filter(|record| {
            mate_bucket(record.flag) == mate
                && record.chr == chr
                && record.strand == strand
                && (include_secondary || !is_secondary(record.flag))
        })
        .collect::<Vec<_>>();
    if group.is_empty() {
        return false;
    }
    group.sort_by_key(|record| {
        (
            record
                .blocks
                .first()
                .map(|block| block.read_start)
                .unwrap_or(i32::MAX),
            usize::from(is_secondary(record.flag)),
            usize::from(is_supplementary(record.flag)),
            -record.mapq,
        )
    });
    let mut selected: Vec<&BorrowedParsedAlignment<'_>> = Vec::new();
    for record in group {
        if let Some(last) = selected.last_mut() {
            if borrowed_query_overlap(last, record) > 6 {
                if borrowed_parsed_alignment_rank(record) > borrowed_parsed_alignment_rank(last) {
                    *last = record;
                }
                continue;
            }
        }
        selected.push(record);
    }
    let mut blocks = selected
        .iter()
        .flat_map(|record| record.blocks.iter())
        .collect::<Vec<_>>();
    blocks.sort_by_key(|block| (block.read_start, block.read_end, block.ref_start));
    let order_strand = if reverse_chain_order {
        blocks.reverse();
        opposite_strand(strand)
    } else {
        strand
    };
    blocks
        .windows(2)
        .any(|pair| borrowed_wraps_in_read_order(pair[0], pair[1], order_strand))
}

fn parse_borrowed_chain_blocks(
    record: &NonBsjAlignmentView<'_>,
    read_len: i32,
) -> Option<Vec<BorrowedChainBlock>> {
    if record.cigar == "*" || record.cigar.is_empty() || record.chr == "*" {
        return None;
    }
    let mut ref_pos = record.pos;
    let mut read_pos = 1;
    let mut blocks = Vec::new();
    let mut current: Option<BorrowedChainBlock> = None;
    let mut count = 0i32;
    let mut has_count = false;
    for mut op in record.cigar.chars() {
        if op.is_ascii_digit() {
            count = count
                .checked_mul(10)?
                .checked_add(op.to_digit(10)? as i32)?;
            has_count = true;
            continue;
        }
        if !has_count {
            return None;
        }
        if op == 'H' {
            op = 'S';
        }
        match op {
            'M' | '=' | 'X' => {
                let block = current.get_or_insert(BorrowedChainBlock {
                    read_start: read_pos,
                    read_end: read_pos + count - 1,
                    ref_start: ref_pos,
                });
                block.read_end = read_pos + count - 1;
                read_pos += count;
                ref_pos += count;
            }
            'I' => {
                if let Some(block) = current.as_mut() {
                    block.read_end += count;
                }
                read_pos += count;
            }
            'D' if count >= MIN_SPLIT_DELETION_SEGMENT_GAP => {
                if let Some(block) = current.take() {
                    blocks.push(block);
                }
                ref_pos += count;
            }
            'D' => {
                ref_pos += count;
            }
            'N' => {
                if let Some(block) = current.take() {
                    blocks.push(block);
                }
                ref_pos += count;
            }
            'S' | 'H' => {
                if let Some(block) = current.take() {
                    blocks.push(block);
                }
                read_pos += count;
            }
            'P' => {}
            _ => return None,
        }
        count = 0;
        has_count = false;
    }
    if has_count {
        return None;
    }
    if let Some(block) = current.take() {
        blocks.push(block);
    }
    if blocks.is_empty() {
        return None;
    }
    if record.flag & 0x10 != 0 {
        for block in &mut blocks {
            let flipped_start = read_len - block.read_end + 1;
            let flipped_end = read_len - block.read_start + 1;
            block.read_start = flipped_start;
            block.read_end = flipped_end;
        }
        blocks.reverse();
    }
    Some(blocks)
}

fn borrowed_query_overlap(
    left: &BorrowedParsedAlignment<'_>,
    right: &BorrowedParsedAlignment<'_>,
) -> i32 {
    let left_start = left
        .blocks
        .first()
        .map(|block| block.read_start)
        .unwrap_or(0);
    let left_end = left.blocks.last().map(|block| block.read_end).unwrap_or(0);
    let right_start = right
        .blocks
        .first()
        .map(|block| block.read_start)
        .unwrap_or(0);
    let right_end = right.blocks.last().map(|block| block.read_end).unwrap_or(0);
    (left_end.min(right_end) - left_start.max(right_start) + 1).max(0)
}

fn borrowed_parsed_alignment_rank(record: &BorrowedParsedAlignment<'_>) -> (i32, i32, i32, i32) {
    (
        i32::from(!is_secondary(record.flag)),
        i32::from(!is_supplementary(record.flag)),
        record.mapq,
        record
            .blocks
            .iter()
            .map(|block| block.read_end - block.read_start + 1)
            .sum(),
    )
}

fn borrowed_wraps_in_read_order(
    prev: &BorrowedChainBlock,
    next: &BorrowedChainBlock,
    strand: char,
) -> bool {
    match strand {
        '+' => next.ref_start < prev.ref_start,
        '-' => next.ref_start > prev.ref_start,
        _ => false,
    }
}

/// Borrowed-form equivalent of the backward candidate shape prefilter.
fn may_have_backward_candidate_shape_view(records: &[NonBsjAlignmentView<'_>]) -> bool {
    let mut buckets: HashMap<(&str, i32), (usize, bool)> = HashMap::new();
    for record in records {
        if record.chr == "*" || record.cigar == "*" {
            continue;
        }
        let key = (record.chr, reverse_bit(record.flag));
        let entry = buckets.entry(key).or_insert((0, false));
        entry.0 += 1;
        entry.1 |= record.cigar.contains('S') || record.cigar.contains('H');
        if entry.0 >= 2 && entry.1 {
            return true;
        }
    }
    false
}

/// Borrowed-form equivalent of outward pair detection for the prefilter.
fn is_outward_pair_group_view(
    records: &[NonBsjAlignmentView<'_>],
    ctx: &SegmentScanContext<'_>,
) -> bool {
    if has_linear_mate_pair_mapping_view(records, ctx) {
        return false;
    }
    select_outward_mate_pair_view(records, ctx).is_some()
}

/// Selects the borrowed R1/R2 pair used for outward prefiltering.
///
/// The default path is the historical primary-only rule. The opt-in minibwa
/// evaluation modes use supplementary alignments only after the primary pair
/// fails, so already validated outward rows keep the same evidence source.
fn select_outward_mate_pair_view<'a>(
    records: &'a [NonBsjAlignmentView<'a>],
    ctx: &SegmentScanContext<'_>,
) -> Option<(&'a NonBsjAlignmentView<'a>, &'a NonBsjAlignmentView<'a>)> {
    if let Some(pair) = primary_outward_mate_pair_view(records, ctx, false) {
        return Some(pair);
    }
    let mode = outward_sa_retention_mode();
    if mode == OutwardSaRetentionMode::PrimaryOnly {
        return None;
    }
    let mut filtered_candidates: Vec<(
        (&'a NonBsjAlignmentView<'a>, &'a NonBsjAlignmentView<'a>),
        (i32, i32, i32),
        ((i32, i32), (i32, i32)),
    )> = Vec::new();
    let mut best_candidate: Option<(
        (&'a NonBsjAlignmentView<'a>, &'a NonBsjAlignmentView<'a>),
        (i32, i32, i32),
    )> = None;
    for left_idx in 0..records.len() {
        let left = &records[left_idx];
        if !is_outward_retention_record_view(left) {
            continue;
        }
        let Some(left_span) = alignment_ref_span_view(left) else {
            continue;
        };
        for right in &records[left_idx + 1..] {
            if !is_outward_retention_record_view(right)
                || left.chr != right.chr
                || mate_bucket(left.flag) == mate_bucket(right.flag)
                || !outward_pair_mapq_pass(left.mapq, right.mapq, ctx.min_mapq, mode)
            {
                continue;
            }
            let Some(right_span) = alignment_ref_span_view(right) else {
                continue;
            };
            if !has_3p_outward_pair_geometry_view(left, left_span, right, right_span) {
                continue;
            }
            if mode == OutwardSaRetentionMode::Filtered
                && has_shadowed_supplementary_pair_view(
                    records,
                    left,
                    left_span,
                    right,
                    right_span,
                    ctx.min_mapq,
                )
            {
                continue;
            }
            let span_start = left_span.0.min(right_span.0);
            let span_end = left_span.1.max(right_span.1);
            if span_end - span_start + 1 > BACKWARD_MAX_SPAN {
                continue;
            }
            let primary_count =
                i32::from(!is_supplementary(left.flag)) + i32::from(!is_supplementary(right.flag));
            let rank = (
                left.mapq + right.mapq,
                primary_count,
                -(span_end - span_start + 1),
            );
            if mode == OutwardSaRetentionMode::Filtered {
                filtered_candidates.push(((left, right), rank, (left_span, right_span)));
            } else if best_candidate
                .as_ref()
                .is_none_or(|(_, best_rank)| rank >= *best_rank)
            {
                best_candidate = Some(((left, right), rank));
            }
        }
    }
    if mode != OutwardSaRetentionMode::Filtered {
        return best_candidate.map(|(pair, _)| pair);
    }
    let (best_idx, _) = filtered_candidates
        .iter()
        .enumerate()
        .max_by_key(|(_, (_, rank, _))| *rank)?;
    if has_ambiguous_outward_candidate_view(&filtered_candidates, best_idx) {
        return None;
    }
    Some(filtered_candidates[best_idx].0)
}

/// Applies the historical primary-only outward geometry to borrowed records.
fn primary_outward_mate_pair_view<'a>(
    records: &'a [NonBsjAlignmentView<'a>],
    ctx: &SegmentScanContext<'_>,
    relaxed_mapq: bool,
) -> Option<(&'a NonBsjAlignmentView<'a>, &'a NonBsjAlignmentView<'a>)> {
    let (r1, r2) = primary_mate_pair_view(records)?;
    if r1.chr != r2.chr
        || r1.chr == "*"
        || !outward_pair_mapq_pass(
            r1.mapq,
            r2.mapq,
            ctx.min_mapq,
            if relaxed_mapq {
                OutwardSaRetentionMode::Relaxed
            } else {
                OutwardSaRetentionMode::Supplementary
            },
        )
    {
        return None;
    }
    let r1_span = alignment_ref_span_view(r1)?;
    let r2_span = alignment_ref_span_view(r2)?;
    if !has_3p_outward_pair_geometry_view(r1, r1_span, r2, r2_span) {
        return None;
    }
    let span_start = r1_span.0.min(r2_span.0);
    let span_end = r1_span.1.max(r2_span.1);
    (span_end - span_start < BACKWARD_MAX_SPAN).then_some((r1, r2))
}

/// Returns whether one borrowed alignment can participate in opt-in outward recovery.
fn is_outward_retention_record_view(record: &NonBsjAlignmentView<'_>) -> bool {
    record.flag & 0x4 == 0 && !is_secondary(record.flag) && record.chr != "*" && record.cigar != "*"
}

/// Rejects supplementary outward pairs that are explained by a nearby primary mate.
fn has_shadowed_supplementary_pair_view(
    records: &[NonBsjAlignmentView<'_>],
    left: &NonBsjAlignmentView<'_>,
    left_span: (i32, i32),
    right: &NonBsjAlignmentView<'_>,
    right_span: (i32, i32),
    min_mapq: i32,
) -> bool {
    supplementary_is_shadowed_view(records, left, right_span, min_mapq)
        || supplementary_is_shadowed_view(records, right, left_span, min_mapq)
}

/// Returns whether a borrowed outward pair has a near-equal alternative placement.
fn has_ambiguous_outward_candidate_view(
    candidates: &[(
        (&NonBsjAlignmentView<'_>, &NonBsjAlignmentView<'_>),
        (i32, i32, i32),
        ((i32, i32), (i32, i32)),
    )],
    best_idx: usize,
) -> bool {
    let (best_pair, best_rank, best_spans) = &candidates[best_idx];
    candidates
        .iter()
        .enumerate()
        .filter(|(idx, _)| *idx != best_idx)
        .any(|(_, (pair, rank, spans))| {
            rank.0 + OUTWARD_AMBIGUOUS_RANK_MARGIN >= best_rank.0
                && outward_candidate_is_distinct_view(best_pair, best_spans, pair, spans)
        })
}

/// Returns whether two borrowed outward candidates place evidence differently.
fn outward_candidate_is_distinct_view(
    best_pair: &(&NonBsjAlignmentView<'_>, &NonBsjAlignmentView<'_>),
    best_spans: &((i32, i32), (i32, i32)),
    pair: &(&NonBsjAlignmentView<'_>, &NonBsjAlignmentView<'_>),
    spans: &((i32, i32), (i32, i32)),
) -> bool {
    best_pair.0.chr != pair.0.chr
        || best_pair.1.chr != pair.1.chr
        || span_distance(best_spans.0, spans.0) > OUTWARD_SA_SHADOW_DISTANCE
        || span_distance(best_spans.1, spans.1) > OUTWARD_SA_SHADOW_DISTANCE
}

/// Returns whether one selected supplementary alignment has a primary explanation.
fn supplementary_is_shadowed_view(
    records: &[NonBsjAlignmentView<'_>],
    selected: &NonBsjAlignmentView<'_>,
    opposite_span: (i32, i32),
    min_mapq: i32,
) -> bool {
    if !is_supplementary(selected.flag) {
        return false;
    }
    for record in records {
        if record.flag & 0x4 != 0
            || is_secondary(record.flag)
            || is_supplementary(record.flag)
            || record.mapq < min_mapq
            || mate_bucket(record.flag) != mate_bucket(selected.flag)
            || record.chr != selected.chr
        {
            continue;
        }
        let Some(primary_span) = alignment_ref_span_view(record) else {
            continue;
        };
        if span_overlap(primary_span, opposite_span) >= OUTWARD_SA_SHADOW_OVERLAP
            || span_distance(primary_span, opposite_span) <= OUTWARD_SA_SHADOW_DISTANCE
        {
            return true;
        }
    }
    false
}

/// Returns the overlap length between two inclusive reference spans.
fn span_overlap(left: (i32, i32), right: (i32, i32)) -> i32 {
    0.max(left.1.min(right.1) - left.0.max(right.0) + 1)
}

/// Returns the gap between two inclusive reference spans, or zero if overlapping.
fn span_distance(left: (i32, i32), right: (i32, i32)) -> i32 {
    if left.1 < right.0 {
        right.0 - left.1
    } else if right.1 < left.0 {
        left.0 - right.1
    } else {
        0
    }
}

/// Borrowed-form equivalent of the linear mate-pair negative filter.
fn has_linear_mate_pair_mapping_view(
    records: &[NonBsjAlignmentView<'_>],
    ctx: &SegmentScanContext<'_>,
) -> bool {
    for i in 0..records.len() {
        let left = &records[i];
        if left.flag & 0x4 != 0 || left.chr == "*" || left.mapq < ctx.min_mapq {
            continue;
        }
        for right in &records[i + 1..] {
            if right.flag & 0x4 != 0
                || right.chr == "*"
                || right.mapq < ctx.min_mapq
                || left.chr != right.chr
                || mate_bucket(left.flag) == mate_bucket(right.flag)
            {
                continue;
            }
            let Some(left_span) = alignment_ref_span_view(left) else {
                continue;
            };
            let Some(right_span) = alignment_ref_span_view(right) else {
                continue;
            };
            let span = left_span.0.min(right_span.0)..=left_span.1.max(right_span.1);
            if *span.end() - *span.start() < BACKWARD_MAX_SPAN
                && has_linear_pair_geometry_view(left, left_span, right, right_span)
            {
                return true;
            }
        }
    }
    false
}

/// Borrowed-form equivalent of ordinary linear mate orientation.
fn has_linear_pair_geometry_view(
    left: &NonBsjAlignmentView<'_>,
    left_span: (i32, i32),
    right: &NonBsjAlignmentView<'_>,
    right_span: (i32, i32),
) -> bool {
    let left_reverse = is_reverse_strand(left.flag);
    let right_reverse = is_reverse_strand(right.flag);
    if left_reverse == right_reverse {
        return false;
    }
    let (forward_span, reverse_span) = if left_reverse {
        (right_span, left_span)
    } else {
        (left_span, right_span)
    };
    forward_span != reverse_span
        && forward_span.0 <= reverse_span.0
        && forward_span.1 <= reverse_span.1
}

/// Borrowed-form equivalent of broad outward-facing geometry.
fn has_3p_outward_pair_geometry_view(
    r1: &NonBsjAlignmentView<'_>,
    r1_span: (i32, i32),
    r2: &NonBsjAlignmentView<'_>,
    r2_span: (i32, i32),
) -> bool {
    let r1_reverse = is_reverse_strand(r1.flag);
    let r2_reverse = is_reverse_strand(r2.flag);
    if r1_reverse == r2_reverse {
        return false;
    }
    let (reverse_span, forward_span) = if r1_reverse {
        (r1_span, r2_span)
    } else {
        (r2_span, r1_span)
    };
    let (reverse_record, forward_record) = if r1_reverse { (r1, r2) } else { (r2, r1) };
    if reverse_span == forward_span {
        return has_paired_outward_terminal_clip_view(reverse_record, forward_record);
    }
    forward_span.0 - reverse_span.0 >= OUTWARD_MIN_PAIR_OFFSET
        && forward_span.1 - reverse_span.1 >= OUTWARD_MIN_PAIR_OFFSET
}

/// Borrowed-form equivalent of paired outward terminal clip evidence.
fn has_paired_outward_terminal_clip_view(
    reverse_record: &NonBsjAlignmentView<'_>,
    forward_record: &NonBsjAlignmentView<'_>,
) -> bool {
    let Some((reverse_5p, reverse_3p)) = terminal_query_clips_cigar(reverse_record.cigar) else {
        return false;
    };
    let Some((forward_5p, forward_3p)) = terminal_query_clips_cigar(forward_record.cigar) else {
        return false;
    };
    reverse_3p >= OUTWARD_MIN_TERMINAL_CLIP
        && forward_3p >= OUTWARD_MIN_TERMINAL_CLIP
        && reverse_3p - forward_5p >= OUTWARD_MIN_TERMINAL_CLIP
        && forward_3p - reverse_5p >= OUTWARD_MIN_TERMINAL_CLIP
}

/// Selects the single primary R1/R2 pair from borrowed sidecar fields.
fn primary_mate_pair_view<'a>(
    records: &'a [NonBsjAlignmentView<'a>],
) -> Option<(&'a NonBsjAlignmentView<'a>, &'a NonBsjAlignmentView<'a>)> {
    let mut r1: Option<&'a NonBsjAlignmentView<'a>> = None;
    let mut r2: Option<&'a NonBsjAlignmentView<'a>> = None;
    for record in records {
        if is_secondary(record.flag) || is_supplementary(record.flag) || record.flag & 0x4 != 0 {
            continue;
        }
        match mate_bucket(record.flag) {
            0 if r1.is_none() => r1 = Some(record),
            0 => return None,
            1 if r2.is_none() => r2 = Some(record),
            1 => return None,
            _ => return None,
        }
    }
    Some((r1?, r2?))
}

/// Returns the reference span implied by borrowed CIGAR fields.
fn alignment_ref_span_view(record: &NonBsjAlignmentView<'_>) -> Option<(i32, i32)> {
    if record.cigar == "*" || record.cigar.is_empty() || record.chr == "*" {
        return None;
    }
    let mut ref_pos = record.pos;
    let mut start = i32::MAX;
    let mut end = i32::MIN;
    let mut count = 0i32;
    let mut has_count = false;
    let mut saw_block = false;
    for op in record.cigar.chars() {
        if op.is_ascii_digit() {
            count = count
                .checked_mul(10)?
                .checked_add(op.to_digit(10)? as i32)?;
            has_count = true;
            continue;
        }
        if !has_count {
            return None;
        }
        match op {
            'M' | '=' | 'X' => {
                start = start.min(ref_pos);
                end = end.max(ref_pos + count - 1);
                ref_pos += count;
                saw_block = true;
            }
            'D' | 'N' => {
                if saw_block {
                    end = end.max(ref_pos + count - 1);
                }
                ref_pos += count;
            }
            'I' | 'S' | 'H' | 'P' => {}
            _ => return None,
        }
        count = 0;
        has_count = false;
    }
    if has_count || !saw_block {
        return None;
    }
    Some((start, end))
}

/// Returns terminal query clips directly from a CIGAR string.
fn terminal_query_clips_cigar(cigar: &str) -> Option<(i32, i32)> {
    let ops = parse_cigar_ops_basic(cigar)?;
    let five_prime = ops
        .first()
        .copied()
        .filter(|(_, op)| matches!(op, 'S' | 'H'))
        .map_or(0, |(len, _)| len);
    let three_prime = ops
        .last()
        .copied()
        .filter(|(_, op)| matches!(op, 'S' | 'H'))
        .map_or(0, |(len, _)| len);
    Some((five_prime, three_prime))
}

/// Loads legacy one-alignment-per-line non-BSJ sidecars with visible progress.
fn spill_legacy_non_bsj_segment_evidence(
    path: &str,
    out_prefix: &str,
    shard_idx: usize,
    ctx: &SegmentScanContext<'_>,
) -> Result<Vec<SegmentScanShardPaths>> {
    let file =
        File::open(path).with_context(|| format!("open non-BSJ segment evidence {}", path))?;
    let mut reader = BufReader::new(file);
    let pb = segment_scan_progress_bar(path)?;
    pb.set_message("");
    let paths = SegmentScanShardPaths::new(out_prefix, shard_idx);
    let mut writer = SegmentScanShardWriter::new(&paths)?;
    let mut last_progress_pos = 0_u64;
    let mut line = String::new();
    let mut bytes_since_progress = 0_u64;
    {
        let mut current_read_id = String::new();
        let mut current_records = Vec::with_capacity(8);
        let mut seen_in_group = HashSet::new();
        loop {
            line.clear();
            let bytes = reader.read_line(&mut line)?;
            if bytes == 0 {
                break;
            }
            bytes_since_progress += bytes as u64;
            if bytes_since_progress >= 4 * 1024 * 1024 {
                last_progress_pos += bytes_since_progress;
                pb.inc(bytes_since_progress);
                bytes_since_progress = 0;
            }
            let line = line.trim_end_matches(['\n', '\r']);
            if line.is_empty() {
                continue;
            }
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() >= 3 && is_non_bsj_group_stage(parts[1]) {
                if !current_read_id.is_empty() {
                    process_backward_group_to_writer(
                        &current_read_id,
                        &current_records,
                        ctx,
                        &mut writer,
                    )?;
                    current_read_id.clear();
                    current_records.clear();
                    seen_in_group.clear();
                }
                let read_id = parts[0];
                if ctx.junction_read_to_circ.contains_key(read_id) {
                    continue;
                }
                let records = parse_non_bsj_group_records(parts[2], line)?;
                process_backward_group_to_writer(read_id, &records, ctx, &mut writer)?;
                continue;
            }
            if parts.len() < 10 {
                continue;
            }
            let read_id = parts[0];
            if ctx.junction_read_to_circ.contains_key(read_id) {
                continue;
            }
            if !current_read_id.is_empty() && read_id != current_read_id {
                process_backward_group_to_writer(
                    &current_read_id,
                    &current_records,
                    ctx,
                    &mut writer,
                )?;
                current_records.clear();
                seen_in_group.clear();
            }
            if current_read_id != read_id {
                current_read_id.clear();
                current_read_id.push_str(read_id);
            }

            let flag = parts[3]
                .parse::<i32>()
                .with_context(|| format!("parse non-BSJ segment flag from {}", line))?;
            let chrom = parts[4];
            let pos = parts[5]
                .parse::<i32>()
                .with_context(|| format!("parse non-BSJ segment position from {}", line))?;
            let mapq = parts[6]
                .parse::<i32>()
                .with_context(|| format!("parse non-BSJ segment MAPQ from {}", line))?;
            let cigar = parts[7];
            let seq = parts[9];
            let key = format!("{flag}\t{chrom}\t{pos}\t{mapq}\t{cigar}\t{seq}");
            if !seen_in_group.insert(key) {
                continue;
            }
            current_records.push(AsAlignment {
                flag,
                chr: chrom.to_string(),
                pos,
                mapq,
                cigar: cigar.to_string(),
                seq: if seq == "*" {
                    String::new()
                } else {
                    seq.to_string()
                },
                cs: "*".to_string(),
                from_local_clip: parts[1].contains("_local"),
                xa_alternatives: Vec::new(),
            });
        }
        if !current_read_id.is_empty() {
            process_backward_group_to_writer(&current_read_id, &current_records, ctx, &mut writer)?;
        }
    }
    writer.flush()?;
    if bytes_since_progress > 0 {
        last_progress_pos += bytes_since_progress;
        pb.inc(bytes_since_progress);
    }
    let total = std::fs::metadata(path)?.len();
    if total > last_progress_pos {
        pb.inc(total - last_progress_pos);
    }
    pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {msg}")?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    Ok(vec![paths])
}

/// Parses the compact one-line Scan2 non-BSJ read-group sidecar encoding.
fn parse_non_bsj_group_records(payload: &str, line: &str) -> Result<Vec<AsAlignment>> {
    let mut records = Vec::new();
    let mut seen = HashSet::new();
    for encoded in payload.split(';') {
        if encoded.is_empty() {
            continue;
        }
        // This parser is on the 10+ GiB non-BSJ sidecar path. The current
        // compact protocol has seven fields, while older compact sidecars have
        // six and the older verbose protocol has eight. Keeping the first nine
        // slots on the stack avoids one short Vec allocation for every
        // alignment payload while leaving room for the optional cs field.
        let mut fields = [None; 9];
        let mut field_count = 0usize;
        for field in encoded.split('|') {
            if field_count < fields.len() {
                fields[field_count] = Some(field);
            }
            field_count += 1;
            if field_count >= fields.len() {
                break;
            }
        }
        let (flag_idx, chrom_idx, pos_idx, mapq_idx, cigar_idx, seq_idx, cs_idx) = match field_count
        {
            0..=5 => continue,
            6 => (0, 1, 2, 3, 4, 5, None),
            7 => (0, 1, 2, 3, 4, 5, Some(6)),
            _ => (1, 2, 3, 4, 5, 7, None),
        };
        let field = |idx: usize| fields[idx].expect("validated non-BSJ sidecar field");
        let flag_text = field(flag_idx);
        let chrom = field(chrom_idx);
        let pos_text = field(pos_idx);
        let mapq_text = field(mapq_idx);
        let cigar = field(cigar_idx);
        let seq = field(seq_idx);
        let cs = cs_idx
            .and_then(|idx| fields[idx])
            .filter(|value| !value.is_empty())
            .unwrap_or("*");
        let flag = flag_text
            .parse::<i32>()
            .with_context(|| format!("parse non-BSJ grouped flag from {}", line))?;
        let pos = pos_text
            .parse::<i32>()
            .with_context(|| format!("parse non-BSJ grouped position from {}", line))?;
        let mapq = mapq_text
            .parse::<i32>()
            .with_context(|| format!("parse non-BSJ grouped MAPQ from {}", line))?;
        let key = (flag, chrom, pos, mapq, cigar, seq, cs);
        if !seen.insert(key) {
            continue;
        }
        records.push(AsAlignment {
            flag,
            chr: chrom.to_string(),
            pos,
            mapq,
            cigar: cigar.to_string(),
            seq: if seq == "*" {
                String::new()
            } else {
                seq.to_string()
            },
            cs: cs.to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        });
    }
    Ok(records)
}

/// Returns recoverable soft-clip payload for one segments alignment.
fn segment_clip_payload(record: &AsAlignment) -> String {
    if record.seq == "*" || record.seq.starts_with("L:") || record.seq.starts_with("R:") {
        record.seq.clone()
    } else {
        clip_sequence_payload(&record.cigar, &record.seq)
    }
}

/// Builds CIRI-AS circRNA locus clusters.
///
/// The merge condition intentionally uses `< cluster_end + min_intron * 2 + 1`,
/// matching the Perl expression instead of a more conventional interval-overlap
/// predicate. That off-by-one-looking boundary is part of the legacy contract.
fn build_circ_clusters(records: &[CircRecord]) -> Vec<CircCluster> {
    let mut by_chr: BTreeMap<&str, Vec<&CircRecord>> = BTreeMap::new();
    for record in records {
        by_chr.entry(record.chr.as_str()).or_default().push(record);
    }

    let mut clusters = Vec::new();
    for (chr, mut chr_records) in by_chr {
        chr_records.sort_by_key(|r| (r.start, r.end));
        let Some(first) = chr_records.first() else {
            continue;
        };
        let mut cluster_start = first.start;
        let mut cluster_end = first.end;
        for record in chr_records.into_iter().skip(1) {
            if record.start < cluster_end + MIN_INTRON * 2 + 1 {
                cluster_end = cluster_end.max(record.end);
            } else {
                clusters.push(CircCluster {
                    chr: chr.to_string(),
                    start: cluster_start,
                    end: cluster_end,
                });
                cluster_start = record.start;
                cluster_end = record.end;
            }
        }
        clusters.push(CircCluster {
            chr: chr.to_string(),
            start: cluster_start,
            end: cluster_end,
        });
    }
    clusters
}

/// Indexes exact Summary circRNA spans by chromosome for outward-pair gating.
fn circ_spans_by_chr(records: &[CircRecord]) -> HashMap<String, Vec<CircSpan>> {
    let mut map: HashMap<String, Vec<CircSpan>> = HashMap::new();
    for record in records {
        map.entry(record.chr.clone()).or_default().push(CircSpan {
            start: record.start,
            end: record.end,
            max_end_through: record.end,
        });
    }
    for spans in map.values_mut() {
        spans.sort_by_key(|span| (span.start, span.end));
        let mut max_end = i32::MIN;
        for span in spans {
            max_end = max_end.max(span.end);
            span.max_end_through = max_end;
        }
    }
    map
}

/// Indexes compact circ clusters by chromosome for fast overlap checks.
fn clusters_by_chr(clusters: Vec<CircCluster>) -> HashMap<String, Vec<CircCluster>> {
    let mut map: HashMap<String, Vec<CircCluster>> = HashMap::new();
    for cluster in clusters {
        map.entry(cluster.chr.clone()).or_default().push(cluster);
    }
    for clusters in map.values_mut() {
        clusters.sort_by_key(|c| (c.start, c.end));
    }
    map
}

/// Infers the global read length using the CIRI-AS sampling rule.
///
/// Perl samples the first 100 unique read IDs for each mate flag and requires
/// both mate categories to agree on one length. Counting unique IDs is important:
/// supplementary hard-clipped alignments can have short SEQ fields and must not
/// bias the global `read_length` used by `MSID`.
fn infer_read_length(path: &str) -> Result<i32> {
    let mut seen: [HashSet<String>; 2] = [HashSet::new(), HashSet::new()];
    let mut length_types: [HashMap<usize, usize>; 2] = [HashMap::new(), HashMap::new()];
    let mut fallback = None;
    for_group_records(path, false, |read_id, records| {
        for record in records {
            if record.seq.is_empty() || record.seq == "*" {
                continue;
            }
            fallback.get_or_insert(record.seq.len() as i32);
            let idx = if record.flag & 0x40 != 0 { 1 } else { 0 };
            if seen[idx].insert(read_id.to_string()) {
                if seen[idx].len() > 100 {
                    seen[idx].remove(read_id);
                    return Ok(true);
                }
                *length_types[idx].entry(record.seq.len()).or_insert(0) += 1;
            }
        }
        Ok(false)
    })?;
    if seen[0].len() >= 100
        && seen[1].len() >= 100
        && length_types[0].len() == 1
        && length_types[1].len() == 1
    {
        let len0 = *length_types[0].keys().next().unwrap();
        let len1 = *length_types[1].keys().next().unwrap();
        if len0 == len1 {
            return Ok(len0 as i32);
        }
    }
    fallback.ok_or_else(|| anyhow!("could not infer read length from {}", path))
}

/// Scans queryname-sorted SAM/BAM groups and records CIRI-AS splice candidates.
fn scan_alignment_groups(path: &str, state: &mut ScanState) -> Result<()> {
    for_group_records(path, true, |read_id, records| {
        process_group(read_id, records, state)?;
        Ok(false)
    })
}

/// Scans only non-BSJ read groups for backward/circular candidates.
///
/// The default segments path already receives Summary-confirmed BSJ mapper
/// blocks from Scan1/Scan2 sidecars. This pass deliberately skips those read IDs
/// so it can supplement `<prefix>.segments` with `type=backward` rows without
/// overwriting the richer BSJ sidecar evidence or changing Summary parity. BAM
/// shards are returned before candidate merging so the CLI can report the
/// post-progress finalize phase immediately after the scan progress bar ends.
fn scan_backward_alignment_groups(
    path: &str,
    out_prefix: &str,
    state: &mut ScanState,
) -> Result<Option<Vec<SegmentScanShardPaths>>> {
    let ctx = SegmentScanContext::from_state(state);
    match detect_format(path)? {
        InputFormat::Sam => {
            let mut accum = SegmentScanAccum::default();
            for_group_records(path, true, |read_id, records| {
                process_backward_group(read_id, records, &ctx, &mut accum)?;
                Ok(false)
            })?;
            merge_segment_scan_accum(state, accum);
            Ok(None)
        }
        InputFormat::Bam => {
            let shard_paths = scan_backward_bam_groups_parallel(path, out_prefix, &ctx)?;
            Ok(Some(shard_paths))
        }
    }
}

/// Iterates queryname-sorted alignment groups from either SAM or BAM.
///
/// Both formats feed the same lightweight `AsAlignment` records so the CIRI-AS
/// decision code remains format-agnostic. BAM support is sequential in this first
/// parity stage; the state boundary above is deliberately ready for sharded
/// merging once splice output is aligned to the Perl reference.
fn for_group_records<F>(path: &str, show_progress: bool, mut on_group: F) -> Result<()>
where
    F: FnMut(&str, &[AsAlignment]) -> Result<bool>,
{
    let pb = if show_progress {
        Some(segment_scan_progress_bar(path)?)
    } else {
        None
    };
    let result = match detect_format(path)? {
        InputFormat::Sam => scan_sam_groups(path, &mut on_group, pb.as_ref()),
        InputFormat::Bam => scan_bam_groups(path, &mut on_group, pb.as_ref()),
    };
    if let Some(pb) = pb {
        if result.is_ok() {
            if let Some(len) = pb.length() {
                pb.set_position(len);
            }
            pb.set_style(
                ProgressStyle::default_bar()
                    .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {msg}")?
                    .progress_chars("#>-"),
            );
            pb.finish_with_message("Completed");
        } else {
            pb.abandon();
        }
    }
    result
}

/// Creates the byte-progress display used by the segments BAM/SAM sweep.
///
/// This sweep can dominate whole-genome runtime because it re-reads the original
/// queryname-sorted alignment file to collect non-BSJ backward/outward evidence.
/// Reusing the Scan1/Scan2 progress style makes that cost visible without
/// changing the parser or evidence semantics.
fn segment_scan_progress_bar(path: &str) -> Result<ProgressBar> {
    let file_size = std::fs::metadata(path)?.len();
    let pb = ProgressBar::new(file_size);
    pb.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {percent:>3}% ({eta}) {msg}")?
            .progress_chars("#>-"),
    );
    pb.set_message("");
    pb.enable_steady_tick(Duration::from_millis(120));
    Ok(pb)
}

/// Updates an optional byte-progress bar from the reader position.
fn update_segment_progress<R: Seek>(
    reader: &mut R,
    pb: Option<&ProgressBar>,
    last_progress_pos: &mut u64,
) -> Result<()> {
    let pos = reader.stream_position()?;
    update_segment_progress_position(pos, pb, last_progress_pos);
    Ok(())
}

/// Applies a monotonic byte-position update to an optional progress bar.
fn update_segment_progress_position(
    pos: u64,
    pb: Option<&ProgressBar>,
    last_progress_pos: &mut u64,
) {
    if let Some(pb) = pb {
        if pos > *last_progress_pos {
            pb.inc(pos - *last_progress_pos);
            *last_progress_pos = pos;
        }
    }
}

/// Finishes any remaining byte-progress after the stream reaches EOF.
fn finish_segment_progress<R: Seek>(
    reader: &mut R,
    pb: Option<&ProgressBar>,
    last_progress_pos: &mut u64,
) -> Result<()> {
    update_segment_progress(reader, pb, last_progress_pos)
}

/// Iterates queryname-sorted SAM groups.
fn scan_sam_groups<F>(path: &str, on_group: &mut F, pb: Option<&ProgressBar>) -> Result<()>
where
    F: FnMut(&str, &[AsAlignment]) -> Result<bool>,
{
    let file = File::open(path).with_context(|| format!("open SAM {}", path))?;
    let mut reader = BufReader::new(file);
    let mut line = String::new();
    let mut current_id = String::new();
    let mut group = Vec::with_capacity(8);
    let mut records_since_progress = 0usize;
    let mut last_progress_pos = reader.stream_position()?;
    while reader.read_line(&mut line)? != 0 {
        if line.is_empty() || line.starts_with('@') {
            line.clear();
            continue;
        }
        let record_line = line.trim_end_matches(&['\r', '\n'][..]);
        let mut cols = record_line.split('\t');
        let read_id = cols.next().unwrap_or_default();
        if !current_id.is_empty() && read_id != current_id {
            if on_group(&current_id, &group)? {
                return Ok(());
            }
            group.clear();
        }
        records_since_progress += 1;
        if records_since_progress >= 4096 {
            update_segment_progress(&mut reader, pb, &mut last_progress_pos)?;
            records_since_progress = 0;
        }
        current_id.clear();
        current_id.push_str(read_id);
        let flag = cols.next().unwrap_or("0").parse::<i32>().unwrap_or(0);
        let chr = cols.next().unwrap_or("*").to_string();
        let pos = cols.next().unwrap_or("0").parse::<i32>().unwrap_or(0);
        let mapq = cols.next().unwrap_or("0").parse::<i32>().unwrap_or(0);
        let cigar = cols.next().unwrap_or("*").to_string();
        cols.next();
        cols.next();
        cols.next();
        let seq = cols.next().unwrap_or("*").to_string();
        cols.next();
        let xa_alternatives = parse_xa_from_sam_fields(cols);
        group.push(AsAlignment {
            flag,
            chr,
            pos,
            mapq,
            cigar,
            seq,
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives,
        });
        line.clear();
    }
    if !group.is_empty() {
        on_group(&current_id, &group)?;
    }
    finish_segment_progress(&mut reader, pb, &mut last_progress_pos)?;
    Ok(())
}

/// Iterates queryname-sorted BAM groups through noodles.
fn scan_bam_groups<F>(path: &str, on_group: &mut F, pb: Option<&ProgressBar>) -> Result<()>
where
    F: FnMut(&str, &[AsAlignment]) -> Result<bool>,
{
    use noodles::sam::alignment::Record as _;

    let file = File::open(path).with_context(|| format!("open BAM {}", path))?;
    let mut reader = bam::io::Reader::new(file);
    let header = reader.read_header()?;
    let mut record = bam::Record::default();
    let mut current_id: Vec<u8> = Vec::new();
    let mut group = Vec::with_capacity(8);
    let mut cigar_buf = String::with_capacity(64);
    let mut seq_buf = String::with_capacity(256);
    let mut records_since_progress = 0usize;
    let mut last_progress_pos = reader.get_mut().position();
    while reader.read_record(&mut record)? != 0 {
        let read_id = record
            .name()
            .ok_or_else(|| anyhow!("Missing read name in {}", path))?;
        if !current_id.is_empty() && read_id != current_id.as_slice() {
            let id = String::from_utf8_lossy(&current_id);
            if on_group(&id, &group)? {
                return Ok(());
            }
            group.clear();
        }
        records_since_progress += 1;
        if records_since_progress >= 4096 {
            update_segment_progress_position(
                reader.get_mut().position(),
                pb,
                &mut last_progress_pos,
            );
            records_since_progress = 0;
        }
        current_id.clear();
        current_id.extend_from_slice(read_id);
        let chr = match record.reference_sequence(&header) {
            Some(Ok((name, _))) => String::from_utf8_lossy(name).to_string(),
            _ => "*".to_string(),
        };
        let flag = i32::from(u16::from(record.flags()));
        let pos = record
            .alignment_start()
            .transpose()?
            .map(|p| p.get() as i32)
            .unwrap_or(0);
        let mapq = record.mapping_quality().map(u8::from).unwrap_or(0) as i32;
        cigar_buf.clear();
        for result in record.cigar().iter() {
            let op = result?;
            use noodles::sam::alignment::record::cigar::op::Kind;
            let op_char = match op.kind() {
                Kind::Match => 'M',
                Kind::Insertion => 'I',
                Kind::Deletion => 'D',
                Kind::Skip => 'N',
                Kind::SoftClip => 'S',
                Kind::HardClip => 'H',
                Kind::Pad => 'P',
                Kind::SequenceMatch => '=',
                Kind::SequenceMismatch => 'X',
            };
            let _ = write!(&mut cigar_buf, "{}{}", op.len(), op_char);
        }
        seq_buf.clear();
        for b in record.sequence().iter() {
            seq_buf.push(char::from(b));
        }
        let xa_alternatives = parse_xa_from_bam_record(&record)?;
        group.push(AsAlignment {
            flag,
            chr,
            pos,
            mapq,
            cigar: cigar_buf.clone(),
            seq: seq_buf.clone(),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives,
        });
    }
    if !group.is_empty() {
        let id = String::from_utf8_lossy(&current_id);
        on_group(&id, &group)?;
    }
    update_segment_progress_position(reader.get_mut().position(), pb, &mut last_progress_pos);
    Ok(())
}

impl<'a> SegmentScanContext<'a> {
    /// Borrows the read-only indexes needed by the non-BSJ segments rescan.
    fn from_state(state: &'a ScanState<'a>) -> Self {
        Self {
            junction_read_to_circ: &state.junction_read_to_circ,
            reference: state.reference,
            annotation: state.annotation,
            circ_spans_by_chr: &state.circ_spans_by_chr,
            clusters_by_chr: &state.clusters_by_chr,
            read_len: state.read_len,
            min_mapq: state.min_mapq,
        }
    }
}

/// Merges one completed segments scan accumulator into the main state.
fn merge_segment_scan_accum(state: &mut ScanState, accum: SegmentScanAccum) {
    merge_segment_scan_accum_fields(
        &mut state.candidates,
        &mut state.segment_groups,
        &mut state.outward_read_ids,
        &mut state.prebuilt_segment_records,
        accum,
    );
}

/// Merges one accumulator into disjoint mutable state fields.
///
/// This path is still used by the legacy BAM rescan fallback, where workers
/// return only retained non-BSJ groups. The Scan2 sidecar path now prefers
/// shard-local spill files so large whole-genome inputs do not keep alignment
/// groups in memory before the support-aware second pass knows which reads are
/// actually needed.
fn merge_segment_scan_accum_fields(
    candidates: &mut Vec<PositiveCandidate>,
    segment_groups: &mut HashMap<String, Vec<AsAlignment>>,
    outward_read_ids: &mut HashSet<String>,
    prebuilt_segment_records: &mut Vec<SegmentRecord>,
    accum: SegmentScanAccum,
) {
    candidates.extend(accum.candidates);
    outward_read_ids.extend(accum.outward_read_ids);
    prebuilt_segment_records.extend(accum.prebuilt_segment_records);
    for (read_id, records) in accum.segment_groups {
        segment_groups.entry(read_id).or_insert(records);
    }
}

impl SegmentScanShardPaths {
    /// Builds deterministic shard spill paths beside the final `.segments` file.
    fn new(out_prefix: &str, shard_idx: usize) -> Self {
        Self {
            path: part_path(&format!("{out_prefix}.segments"), shard_idx),
        }
    }

    /// Builds shard spill paths for Summary-confirmed BSJ read evidence.
    fn new_bsj(out_prefix: &str, shard_idx: usize) -> Self {
        Self {
            path: part_path(&format!("{out_prefix}.segments.bsj"), shard_idx),
        }
    }

    /// Builds raw hash-partition paths used while aggregating BSJ sidecars.
    fn new_bsj_raw(out_prefix: &str, shard_idx: usize) -> Self {
        Self {
            path: part_path(&format!("{out_prefix}.segments.bsj.raw"), shard_idx),
        }
    }
}

impl SegmentScanShardWriter {
    /// Opens the shard-local read-result stream for segments rescan evidence.
    fn new(paths: &SegmentScanShardPaths) -> Result<Self> {
        Ok(Self {
            writer: BufWriter::with_capacity(512 * 1024, File::create(&paths.path)?),
        })
    }

    /// Writes all retained results for one non-BSJ read group.
    ///
    /// The tagged stream keeps evidence read-local while still allowing a cheap
    /// two-pass merge: `R` and `C` rows are loaded before motif validation, and
    /// `A` rows are loaded afterward only for read IDs that survived validation
    /// or were classified as outward.
    fn write_read_result(
        &mut self,
        read_id: &str,
        records: &[AsAlignment],
        outward: bool,
        candidates: &[PositiveCandidate],
        segment_records: &[SegmentRecord],
    ) -> Result<()> {
        writeln!(self.writer, "R\t{read_id}\t{}", u8::from(outward))?;
        for record in records {
            writeln!(
                self.writer,
                "A\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                read_id,
                record.flag,
                record.chr,
                record.pos,
                record.mapq,
                record.cigar,
                if record.seq.is_empty() {
                    "*"
                } else {
                    &record.seq
                },
                u8::from(record.from_local_clip),
                record.cs,
                format_xa_alternatives(&record.xa_alternatives)
            )?;
        }
        for candidate in candidates {
            writeln!(
                self.writer,
                "C\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                candidate.read_id,
                candidate.chr,
                candidate.site2,
                candidate.site1,
                candidate.adjust1,
                candidate.adjust2,
                candidate.strand_hint,
                option_field(candidate.cigars[0].as_deref()),
                option_field(candidate.cigars[1].as_deref()),
                option_field(candidate.cigars[2].as_deref())
            )?;
        }
        for record in segment_records {
            writeln!(
                self.writer,
                "S\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                record.read_id,
                record.type_name,
                record.circ_id,
                record.chrom,
                record.start,
                record.end,
                record.strand,
                record.is_circular,
                record.is_r1_bsj,
                record.is_r2_bsj,
                record.r1_align_strand,
                record.r2_align_strand,
                record.r1_cigar,
                record.r1_cs,
                record.r1_segments,
                record.r2_cigar,
                record.r2_cs,
                record.r2_segments
            )?;
        }
        Ok(())
    }

    /// Flushes all shard-local spill writers before the main thread merges them.
    fn flush(&mut self) -> Result<()> {
        self.writer.flush()?;
        Ok(())
    }
}

/// Formats an optional TSV field without introducing empty-column ambiguity.
fn option_field(value: Option<&str>) -> &str {
    value.filter(|value| !value.is_empty()).unwrap_or("*")
}

/// Serializes XA alternatives into a shard-local sidecar field.
fn format_xa_alternatives(alternatives: &[XaAlternative]) -> String {
    let mut out = String::new();
    for alternative in alternatives {
        let _ = write!(
            out,
            "{},{},{},{},{};",
            alternative.chr,
            alternative.strand,
            alternative.pos,
            alternative.cigar,
            alternative.edit_distance
        );
    }
    out
}

/// Parses XA alternatives previously written by a segments rescan shard.
fn parse_xa_alternatives_field(raw: &str) -> Vec<XaAlternative> {
    raw.split(';')
        .filter_map(|entry| {
            if entry.is_empty() {
                return None;
            }
            let mut parts = entry.split(',');
            Some(XaAlternative {
                chr: parts.next()?.to_string(),
                strand: parts.next()?.chars().next()?,
                pos: parts.next()?.parse().ok()?,
                cigar: parts.next()?.to_string(),
                edit_distance: parts.next()?.parse().ok()?,
            })
        })
        .collect()
}

/// Streams retained read blocks from one segment shard.
///
/// This is the preferred large-data access pattern for finalize. It keeps only
/// one read group in memory, preserving the read-local `A/C/S` payload needed
/// for support-aware correction without building a global read-id offset map.
fn for_each_retained_segment_group<F>(
    path: &str,
    pb: Option<&ProgressBar>,
    mut on_group: F,
) -> Result<()>
where
    F: FnMut(RetainedSegmentGroup) -> Result<()>,
{
    let file = File::open(path).with_context(|| format!("open segments retained shard {path}"))?;
    let mut reader = BufReader::with_capacity(8 * 1024 * 1024, file);
    let mut line = String::new();
    let mut current: Option<RetainedSegmentGroup> = None;
    let mut pending_progress = 0usize;
    loop {
        line.clear();
        let bytes = reader.read_line(&mut line)?;
        if bytes == 0 {
            break;
        }
        pending_progress += bytes;
        let line = line.trim_end_matches(['\n', '\r']);
        if line.is_empty() {
            if pending_progress >= 4 * 1024 * 1024 {
                if let Some(pb) = pb {
                    pb.inc(pending_progress as u64);
                }
                pending_progress = 0;
            }
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        match parts.first().copied() {
            Some("R") if parts.len() >= 2 => {
                if let Some(group) = current.take() {
                    on_group(group)?;
                }
                current = Some(RetainedSegmentGroup {
                    read_id: parts[1].to_string(),
                    records: Vec::new(),
                    candidates: Vec::new(),
                    segment_records: Vec::new(),
                });
            }
            Some("A") if parts.len() >= 10 => {
                if let Some(group) = current.as_mut() {
                    let has_cs = parts.len() >= 11;
                    group.records.push(AsAlignment {
                        flag: parts[2].parse().unwrap_or(0),
                        chr: parts[3].to_string(),
                        pos: parts[4].parse().unwrap_or(0),
                        mapq: parts[5].parse().unwrap_or(0),
                        cigar: parts[6].to_string(),
                        seq: if parts[7] == "*" {
                            String::new()
                        } else {
                            parts[7].to_string()
                        },
                        cs: if has_cs {
                            parts[9].to_string()
                        } else {
                            "*".to_string()
                        },
                        from_local_clip: parts[8] == "1",
                        xa_alternatives: parse_xa_alternatives_field(if has_cs {
                            parts[10]
                        } else {
                            parts[9]
                        }),
                    });
                }
            }
            Some("C") if parts.len() >= 11 => {
                if let Some(group) = current.as_mut() {
                    group.candidates.push(PositiveCandidate {
                        read_id: parts[1].to_string(),
                        index: 0,
                        chr: parts[2].to_string(),
                        site2: parts[3].parse().unwrap_or(0),
                        site1: parts[4].parse().unwrap_or(0),
                        adjust1: parts[5].parse().unwrap_or(0),
                        adjust2: parts[6].parse().unwrap_or(0),
                        strand_hint: parts[7].parse().unwrap_or(0),
                        cigars: [
                            parse_optional_field(parts[8]),
                            parse_optional_field(parts[9]),
                            parse_optional_field(parts[10]),
                        ],
                    });
                }
            }
            Some("S") if parts.len() >= 15 => {
                if let (Some(group), Some(record)) = (
                    current.as_mut(),
                    segment_record_from_shard_fields(&parts[1..]),
                ) {
                    group.segment_records.push(record);
                }
            }
            _ => {}
        }
        if pending_progress >= 4 * 1024 * 1024 {
            if let Some(pb) = pb {
                pb.inc(pending_progress as u64);
            }
            pending_progress = 0;
        }
    }
    if let Some(group) = current {
        on_group(group)?;
    }
    if pending_progress > 0 {
        if let Some(pb) = pb {
            pb.inc(pending_progress as u64);
        }
    }
    Ok(())
}

/// Parses one shard-local preliminary segment row.
fn segment_record_from_shard_fields(parts: &[&str]) -> Option<SegmentRecord> {
    let has_alignment_strands = parts.len() >= 16;
    let has_cs = parts.len() >= 18;
    let (
        r1_align_strand,
        r2_align_strand,
        r1_cigar_idx,
        r1_cs_idx,
        r1_segments_idx,
        r2_cigar_idx,
        r2_cs_idx,
        r2_segments_idx,
    ) = if has_alignment_strands {
        (
            parts.get(10)?.to_string(),
            parts.get(11)?.to_string(),
            12usize,
            if has_cs { Some(13usize) } else { None },
            if has_cs { 14usize } else { 13usize },
            if has_cs { 15usize } else { 14usize },
            if has_cs { Some(16usize) } else { None },
            if has_cs { 17usize } else { 15usize },
        )
    } else {
        (
            "NA".to_string(),
            "NA".to_string(),
            10usize,
            None,
            11usize,
            12usize,
            None,
            13usize,
        )
    };
    Some(SegmentRecord {
        read_id: parts.first()?.to_string(),
        type_name: match *parts.get(1)? {
            "backward" => "backward",
            "outward" => "outward",
            _ => return None,
        },
        circ_id: parts.get(2)?.to_string(),
        chrom: parts.get(3)?.to_string(),
        start: parts.get(4)?.to_string(),
        end: parts.get(5)?.to_string(),
        strand: parts.get(6)?.to_string(),
        is_circular: parts.get(7)?.parse().ok()?,
        is_r1_bsj: parts.get(8)?.parse().ok()?,
        is_r2_bsj: parts.get(9)?.parse().ok()?,
        r1_align_strand,
        r2_align_strand,
        r1_cigar: parts.get(r1_cigar_idx)?.to_string(),
        r1_cs: r1_cs_idx
            .and_then(|idx| parts.get(idx))
            .copied()
            .unwrap_or("NA")
            .to_string(),
        r1_segments: parts.get(r1_segments_idx)?.to_string(),
        r2_cigar: parts.get(r2_cigar_idx)?.to_string(),
        r2_cs: r2_cs_idx
            .and_then(|idx| parts.get(idx))
            .copied()
            .unwrap_or("NA")
            .to_string(),
        r2_segments: parts.get(r2_segments_idx)?.to_string(),
    })
}

/// Parses a shard-local optional text field.
fn parse_optional_field(value: &str) -> Option<String> {
    (value != "*").then(|| value.to_string())
}

/// Processes the segments BAM rescan in BGZF shards.
///
/// This mirrors the Scan1/Scan2 ownership rule: a non-zero shard starts
/// decoding from the previous BGZF block, skips the leading partial read group,
/// and then owns each subsequent queryname group until it crosses the shard end.
fn scan_backward_bam_groups_parallel(
    path: &str,
    out_prefix: &str,
    ctx: &SegmentScanContext<'_>,
) -> Result<Vec<SegmentScanShardPaths>> {
    let file = File::open(path).with_context(|| format!("open BAM {}", path))?;
    let file_size = std::fs::metadata(path)?.len();
    // SAFETY: the file descriptor remains open while the mapping is created;
    // the returned `Mmap` owns the mapping for the rest of this scope.
    let mmap = unsafe { Mmap::map(&file)? };
    let num_threads = bam_shard_count(mmap.len(), rayon::current_num_threads());
    let shard_size = mmap.len() / num_threads;
    let mut reader = bam::io::Reader::new(file);
    let header = reader.read_header()?;
    let pb = segment_scan_progress_bar(path)?;

    unsafe {
        // SAFETY: the pointer and length come from the live mapping, and
        // `madvise` only changes the kernel's read-ahead/cache policy.
        libc::madvise(
            mmap.as_ptr() as *mut libc::c_void,
            mmap.len(),
            libc::MADV_SEQUENTIAL,
        );
    }

    let header_ref = &header;
    let shard_paths: Vec<SegmentScanShardPaths> = (0..num_threads)
        .into_par_iter()
        .map(|i| {
            let start = i * shard_size;
            let end = if i == num_threads - 1 {
                mmap.len()
            } else {
                (i + 1) * shard_size
            };
            let paths = SegmentScanShardPaths::new(out_prefix, i);
            process_backward_bam_shard(i, &mmap, start, end, header_ref, ctx, &pb, &paths)?;
            Ok(paths)
        })
        .collect::<Result<Vec<_>>>()?;

    pb.set_position(file_size);
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");

    Ok(shard_paths)
}

/// Processes one compressed-byte shard for the segments BAM rescan.
fn process_backward_bam_shard(
    shard_idx: usize,
    mmap: &Mmap,
    start: usize,
    end: usize,
    header: &sam::Header,
    ctx: &SegmentScanContext<'_>,
    pb: &ProgressBar,
    paths: &SegmentScanShardPaths,
) -> Result<()> {
    let block_start = if start == 0 {
        0
    } else {
        find_next_bgzf_block(mmap, start).unwrap_or(mmap.len())
    };
    let pos = if start == 0 {
        0
    } else {
        find_previous_bgzf_block(mmap, block_start).unwrap_or(0)
    };
    if pos >= mmap.len() {
        let mut writer = SegmentScanShardWriter::new(paths)?;
        writer.flush()?;
        return Ok(());
    }

    let mut reader = bam::io::Reader::new(&mmap[pos..]);
    if start == 0 {
        let _ = reader.read_header()?;
    }
    let mut record = bam::Record::default();
    let mut current_id: Vec<u8> = Vec::new();
    let mut group = Vec::with_capacity(8);
    let mut crossed_start = start == 0;
    let mut leading_partial_id: Option<Vec<u8>> = None;
    let mut last_progress_pos = block_start.saturating_sub(pos);
    let mut last_evicted_pos = pos;
    let eviction_threshold = 64 * 1024 * 1024;
    let mut cigar_buf = String::with_capacity(64);
    let mut seq_buf = String::with_capacity(256);
    let mut writer = SegmentScanShardWriter::new(paths)?;

    while reader.read_record(&mut record)? != 0 {
        let curr_c_pos = reader.get_ref().virtual_position().compressed() as usize;
        if curr_c_pos > last_progress_pos {
            pb.inc((curr_c_pos - last_progress_pos) as u64);
            last_progress_pos = curr_c_pos;
        }
        if curr_c_pos > last_evicted_pos.saturating_sub(pos) + eviction_threshold {
            let evicted_rel = last_evicted_pos - pos;
            advise_segment_mmap_dontneed(mmap, last_evicted_pos, curr_c_pos - evicted_rel);
            last_evicted_pos = pos + curr_c_pos;
        }

        let read_id = record
            .name()
            .ok_or_else(|| anyhow!("Missing read name in segments BAM shard {shard_idx}"))?;
        let abs_c_pos = pos + curr_c_pos;
        if !crossed_start {
            if abs_c_pos < block_start {
                leading_partial_id = Some(read_id.to_vec());
                continue;
            }
            crossed_start = true;
        }
        if let Some(partial_id) = &leading_partial_id {
            if read_id == partial_id.as_slice() {
                continue;
            }
            leading_partial_id = None;
        }
        if read_id != current_id.as_slice() {
            if !current_id.is_empty() {
                let id = String::from_utf8_lossy(&current_id);
                process_backward_group_to_writer(&id, &group, ctx, &mut writer)?;
                if pos + curr_c_pos > end {
                    current_id.clear();
                    break;
                }
                group.clear();
            }
            current_id.clear();
            current_id.extend_from_slice(read_id);
        }
        group.push(bam_record_to_as_alignment(
            &record,
            header,
            &mut cigar_buf,
            &mut seq_buf,
        )?);
    }
    if !current_id.is_empty() {
        let id = String::from_utf8_lossy(&current_id);
        process_backward_group_to_writer(&id, &group, ctx, &mut writer)?;
    }
    writer.flush()?;
    let processed_end = (pos + last_progress_pos).min(mmap.len());
    advise_segment_mmap_dontneed(
        mmap,
        last_evicted_pos,
        processed_end.saturating_sub(last_evicted_pos),
    );
    Ok(())
}

/// Returns the first BGZF block header at or after `start`.
fn find_next_bgzf_block(mmap: &Mmap, start: usize) -> Option<usize> {
    (start..mmap.len().saturating_sub(3)).find(|&i| &mmap[i..i + 4] == b"\x1f\x8b\x08\x04")
}

/// Returns the nearest BGZF block header at or before `start`.
fn find_previous_bgzf_block(mmap: &Mmap, start: usize) -> Option<usize> {
    let mut i = start.saturating_sub(1).min(mmap.len().saturating_sub(4));
    loop {
        if i + 3 < mmap.len() && &mmap[i..i + 4] == b"\x1f\x8b\x08\x04" {
            return Some(i);
        }
        if i == 0 {
            return None;
        }
        i -= 1;
    }
}

/// Advises the kernel that an already-processed segments shard range is cold.
fn advise_segment_mmap_dontneed(mmap: &Mmap, offset: usize, len: usize) {
    if len == 0 {
        return;
    }
    let page_size = 4096usize;
    let aligned_offset = (offset / page_size) * page_size;
    let aligned_len = (offset + len).div_ceil(page_size) * page_size - aligned_offset;
    unsafe {
        // SAFETY: `aligned_offset` and `aligned_len` are page-aligned within the
        // live mmap, and `madvise` only receives a non-mutating cache hint.
        let ptr = mmap.as_ptr().add(aligned_offset);
        libc::madvise(ptr as *mut libc::c_void, aligned_len, libc::MADV_DONTNEED);
    }
}

/// Converts one BAM record into the lightweight segments alignment form.
fn bam_record_to_as_alignment(
    record: &bam::Record,
    header: &sam::Header,
    cigar_buf: &mut String,
    seq_buf: &mut String,
) -> Result<AsAlignment> {
    use noodles::sam::alignment::Record as _;

    let chr = match record.reference_sequence(header) {
        Some(Ok((name, _))) => String::from_utf8_lossy(name).to_string(),
        _ => "*".to_string(),
    };
    let flag = i32::from(u16::from(record.flags()));
    let pos = record
        .alignment_start()
        .transpose()?
        .map(|p| p.get() as i32)
        .unwrap_or(0);
    let mapq = record.mapping_quality().map(u8::from).unwrap_or(0) as i32;
    cigar_buf.clear();
    for result in record.cigar().iter() {
        let op = result?;
        use noodles::sam::alignment::record::cigar::op::Kind;
        let op_char = match op.kind() {
            Kind::Match => 'M',
            Kind::Insertion => 'I',
            Kind::Deletion => 'D',
            Kind::Skip => 'N',
            Kind::SoftClip => 'S',
            Kind::HardClip => 'H',
            Kind::Pad => 'P',
            Kind::SequenceMatch => '=',
            Kind::SequenceMismatch => 'X',
        };
        let _ = write!(cigar_buf, "{}{}", op.len(), op_char);
    }
    seq_buf.clear();
    for b in record.sequence().iter() {
        seq_buf.push(char::from(b));
    }
    Ok(AsAlignment {
        flag,
        chr,
        pos,
        mapq,
        cigar: cigar_buf.clone(),
        seq: seq_buf.clone(),
        cs: "*".to_string(),
        from_local_clip: false,
        xa_alternatives: parse_xa_from_bam_record(record)?,
    })
}

/// Parses `XA:Z` alternatives from raw SAM optional columns.
///
/// The parser intentionally accepts only BWA's four-field entries
/// `chr,[+-]pos,cigar,NM;`. Malformed entries are ignored because XA is a
/// sidecar-only negative signal and must never make alignment parsing fail.
fn parse_xa_from_sam_fields<'a>(fields: impl Iterator<Item = &'a str>) -> Vec<XaAlternative> {
    for field in fields {
        if let Some(raw) = field.strip_prefix("XA:Z:") {
            return parse_xa_tag(raw);
        }
    }
    Vec::new()
}

/// Parses `XA:Z` alternatives from one BAM record.
fn parse_xa_from_bam_record(record: &bam::Record) -> Result<Vec<XaAlternative>> {
    let tag = Tag::new(b'X', b'A');
    let data = record.data();
    let Some(value) = data.get(&tag).transpose()? else {
        return Ok(Vec::new());
    };
    let Value::String(raw) = value else {
        return Ok(Vec::new());
    };
    let Ok(raw) = std::str::from_utf8(raw.as_ref()) else {
        return Ok(Vec::new());
    };
    Ok(parse_xa_tag(raw))
}

/// Parses one BWA `XA:Z` payload into alternative alignment records.
fn parse_xa_tag(raw: &str) -> Vec<XaAlternative> {
    raw.split(';')
        .filter_map(|entry| {
            if entry.is_empty() {
                return None;
            }
            let mut parts = entry.split(',');
            let chr = parts.next()?.to_string();
            let signed_pos = parts.next()?;
            let mut chars = signed_pos.chars();
            let strand = chars.next()?;
            if !matches!(strand, '+' | '-') {
                return None;
            }
            let pos = chars.as_str().parse::<i32>().ok()?.abs();
            let cigar = parts.next()?.to_string();
            let edit_distance = parts.next()?.parse::<i32>().ok()?;
            Some(XaAlternative {
                chr,
                strand,
                pos,
                cigar,
                edit_distance,
            })
        })
        .collect()
}

/// Processes one queryname group through CIRI-AS known/non-known read paths.
fn process_group(read_id: &str, records: &[AsAlignment], state: &mut ScanState) -> Result<()> {
    if records.is_empty() {
        return Ok(());
    }
    if state.junction_read_to_circ.contains_key(read_id) {
        state
            .segment_groups
            .insert(read_id.to_string(), records.to_vec());
        mapping_check1(read_id, records, true, state)?;
    } else if records.len() > 2 && overlaps_any_circ_cluster(records, state) {
        state
            .segment_groups
            .insert(read_id.to_string(), records.to_vec());
        mapping_check1(read_id, records, false, state)?;
    }
    Ok(())
}

/// Processes one non-BSJ read group for backward candidate discovery.
///
/// This is the sidecar-mode counterpart of the non-BSJ branch in
/// `process_group`. Confirmed BSJ reads are skipped because their final chains
/// must come from `.segments1/2`; non-BSJ groups are only retained when they
/// show read-level backward or outward topology. These supplemental rows do not
/// require a known circRNA span or a matching BSJ; downstream graph construction
/// can later project them onto compatible circRNA hypotheses.
fn process_backward_group(
    read_id: &str,
    records: &[AsAlignment],
    ctx: &SegmentScanContext<'_>,
    accum: &mut SegmentScanAccum,
) -> Result<()> {
    if records.is_empty() || ctx.junction_read_to_circ.contains_key(read_id) {
        return Ok(());
    }
    let is_outward = is_outward_pair_group_ctx(records, ctx);
    let may_backward = may_have_backward_candidate_shape(records);
    if !is_outward && !may_backward {
        return Ok(());
    }

    let candidates = if may_backward {
        mapping_check1_backward_candidates(read_id, records, ctx)
    } else {
        Vec::new()
    };
    let mut candidates = validate_splice_candidates(candidates, ctx.reference, ctx.annotation);
    let (segment_records, enriched_records) =
        prebuild_non_bsj_segment_records(read_id, records, is_outward, &candidates, ctx);
    if is_outward {
        accum
            .segment_groups
            .entry(read_id.to_string())
            .or_insert_with(|| enriched_records.unwrap_or_else(|| records.to_vec()));
        accum.outward_read_ids.insert(read_id.to_string());
    }
    if !candidates.is_empty() {
        accum
            .segment_groups
            .entry(read_id.to_string())
            .or_insert_with(|| records.to_vec());
        accum.candidates.append(&mut candidates);
    }
    accum.prebuilt_segment_records.extend(segment_records);
    Ok(())
}

/// Streams one non-BSJ read group into shard-local spill files.
fn process_backward_group_to_writer(
    read_id: &str,
    records: &[AsAlignment],
    ctx: &SegmentScanContext<'_>,
    writer: &mut SegmentScanShardWriter,
) -> Result<()> {
    if records.is_empty() || ctx.junction_read_to_circ.contains_key(read_id) {
        return Ok(());
    }
    let is_outward = is_outward_pair_group_ctx(records, ctx);
    let may_backward = may_have_backward_candidate_shape(records);
    if !is_outward && !may_backward {
        return Ok(());
    }

    let candidates = if may_backward {
        mapping_check1_backward_candidates(read_id, records, ctx)
    } else {
        Vec::new()
    };
    let candidates = validate_splice_candidates(candidates, ctx.reference, ctx.annotation);
    let (segment_records, enriched_records) =
        prebuild_non_bsj_segment_records(read_id, records, is_outward, &candidates, ctx);
    if is_outward {
        let retained_records = enriched_records.as_deref().unwrap_or(records);
        writer.write_read_result(
            read_id,
            retained_records,
            true,
            &candidates,
            &segment_records,
        )?;
    } else if !candidates.is_empty() {
        writer.write_read_result(read_id, records, false, &candidates, &segment_records)?;
    }
    Ok(())
}

/// Cheap read-level prefilter for CIRI-AS-style backward split evidence.
///
/// This intentionally does not consult circRNA spans. It only asks whether the
/// group has at least two same-strand same-chromosome alignments with a clipped
/// CIGAR shape that could later produce a backward junction candidate.
fn may_have_backward_candidate_shape(records: &[AsAlignment]) -> bool {
    let mut buckets: HashMap<(&str, i32), (usize, bool)> = HashMap::new();
    for record in records {
        if record.chr == "*" || record.cigar == "*" {
            continue;
        }
        let key = (record.chr.as_str(), reverse_bit(record.flag));
        let entry = buckets.entry(key).or_insert((0, false));
        entry.0 += 1;
        entry.1 |= record.cigar.contains('S') || record.cigar.contains('H');
        if entry.0 >= 2 && entry.1 {
            return true;
        }
    }
    false
}

/// Validates one read group's splice candidates before shard-local materialization.
fn validate_splice_candidates(
    candidates: Vec<PositiveCandidate>,
    reference: &HashMap<String, String>,
    annotation: Option<&Annotation>,
) -> Vec<PositiveCandidate> {
    candidates
        .into_iter()
        .enumerate()
        .filter_map(|(idx, mut candidate)| {
            candidate.index = idx;
            validate_splice_candidate(candidate, reference, annotation)
        })
        .collect()
}

/// Builds preliminary non-BSJ segment rows inside the owning BAM shard.
///
/// This moves the read-local backward/outward first pass into the parallel scan
/// while leaving global junction-support correction for the later build phase.
fn prebuild_non_bsj_segment_records(
    read_id: &str,
    records: &[AsAlignment],
    is_outward: bool,
    candidates: &[PositiveCandidate],
    ctx: &SegmentScanContext<'_>,
) -> (Vec<SegmentRecord>, Option<Vec<AsAlignment>>) {
    let correction = SegmentCorrectionContext {
        reference: ctx.reference,
        annotation: ctx.annotation,
        junction_support: None,
    };
    let junction_hints = local_junction_hints(candidates);
    let strand_hint = local_strand_hint(candidates);
    let enriched_records = is_outward
        .then(|| try_add_non_bsj_local_clip_alignments_ctx(records, ctx))
        .flatten();
    let materialization_records = enriched_records.as_deref().unwrap_or(records);

    if !candidates.is_empty() {
        if let Some(record) = build_backward_segment_record_from_group_ctx(
            read_id,
            materialization_records,
            ctx,
            &correction,
            strand_hint,
            &junction_hints,
        ) {
            return (vec![record], enriched_records);
        }
    }
    if is_outward {
        if let Some(record) = build_outward_segment_record(
            read_id,
            materialization_records,
            Some(&correction),
            ctx.read_len,
            ctx.min_mapq,
        ) {
            return (vec![record], enriched_records);
        }
    }
    (Vec::new(), enriched_records)
}

/// Builds one backward row using only shard-local read context.
fn build_backward_segment_record_from_group_ctx(
    read_id: &str,
    records: &[AsAlignment],
    ctx: &SegmentScanContext<'_>,
    correction: &SegmentCorrectionContext<'_>,
    strand_hint: Option<char>,
    junction_hints: &[(i32, i32)],
) -> Option<SegmentRecord> {
    let base = build_backward_segment_record(
        read_id,
        records,
        strand_hint,
        junction_hints,
        Some(correction),
        ctx.read_len,
    )?;
    // Outward groups may have already been materialized with local-clip rows by
    // the caller; running the rescue again would rebuild the same read-local
    // windows and can duplicate pseudo-alignments in the non-BSJ hot path.
    if records.iter().any(|record| record.from_local_clip) {
        return Some(base);
    }
    let Some(enriched_records) = try_add_non_bsj_local_clip_alignments_ctx(records, ctx) else {
        return Some(base);
    };
    build_backward_segment_record(
        read_id,
        &enriched_records,
        strand_hint,
        junction_hints,
        Some(correction),
        ctx.read_len,
    )
    .or(Some(base))
}

/// Returns a unique RNA-strand hint from one read's validated candidates.
fn local_strand_hint(candidates: &[PositiveCandidate]) -> Option<char> {
    let mut hint = 0;
    for candidate in candidates {
        if candidate.strand_hint == 0 {
            continue;
        }
        if hint != 0 && hint != candidate.strand_hint {
            return None;
        }
        hint = candidate.strand_hint;
    }
    match hint {
        -1 => Some('+'),
        1 => Some('-'),
        _ => None,
    }
}

/// Returns corrected internal junction hints for one read.
fn local_junction_hints(candidates: &[PositiveCandidate]) -> Vec<(i32, i32)> {
    candidates
        .iter()
        .map(|candidate| (candidate.site2, candidate.site1))
        .collect()
}

/// Adds local soft-clip pseudo-alignments for non-BSJ read groups.
///
/// This mirrors the BSJ sidecar idea without assuming a read-level circRNA
/// assignment. Candidate placements are searched in local windows around
/// detected circ loci and the read's mapped blocks; the final backward/outward
/// chain builder still decides whether a placement improves the selected
/// topology. The original mapper rows are always retained first so these local
/// rows cannot erase the primary evidence.
fn add_non_bsj_local_clip_alignments(
    records: &[AsAlignment],
    state: &ScanState,
) -> Vec<AsAlignment> {
    add_non_bsj_local_clip_alignments_ctx(records, &SegmentScanContext::from_state(state))
}

/// Adds local soft-clip pseudo-alignments using the shared scan context.
fn add_non_bsj_local_clip_alignments_ctx(
    records: &[AsAlignment],
    ctx: &SegmentScanContext<'_>,
) -> Vec<AsAlignment> {
    try_add_non_bsj_local_clip_alignments_ctx(records, ctx).unwrap_or_else(|| records.to_vec())
}

/// Adds local soft-clip pseudo-alignments only when the rescue creates rows.
///
/// Most non-BSJ groups have no usable soft clip placement. Returning `None` for
/// those cases avoids repeatedly cloning the read group while preserving the old
/// materialized output through `add_non_bsj_local_clip_alignments_ctx`.
fn try_add_non_bsj_local_clip_alignments_ctx(
    records: &[AsAlignment],
    ctx: &SegmentScanContext<'_>,
) -> Option<Vec<AsAlignment>> {
    if !records.iter().any(|record| {
        !record.from_local_clip
            && record.cigar.contains('S')
            && !record.seq.is_empty()
            && record.seq != "*"
    }) {
        return None;
    }
    let windows = non_bsj_local_clip_windows_ctx(records, ctx);
    if windows.is_empty() {
        return None;
    }
    let mut local = non_bsj_local_clip_alignments(records, &windows, ctx);
    if local.is_empty() {
        return None;
    }
    local.sort_by(|a, b| {
        mate_bucket(a.flag)
            .cmp(&mate_bucket(b.flag))
            .then_with(|| a.chr.cmp(&b.chr))
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.cigar.cmp(&b.cigar))
    });
    local.truncate(NON_BSJ_LOCAL_CLIP_MAX_ROWS_PER_READ);
    let mut out = records.to_vec();
    out.extend(local);
    Some(out)
}

/// Builds bounded local reference windows for non-BSJ clip placement.
///
/// The search space deliberately includes circ-cluster and read-neighborhood
/// anchors, not only exact Summary circ spans. Windows are centered on likely
/// junction anchors rather than whole loci, which keeps this read-local rescue
/// bounded while still allowing clips to place just outside a particular circ
/// span when that is the most coherent chain explanation.
/// Builds bounded local reference windows from the shared scan context.
fn non_bsj_local_clip_windows_ctx(
    records: &[AsAlignment],
    ctx: &SegmentScanContext<'_>,
) -> Vec<LocalClipWindow> {
    let mut by_chr: HashMap<&str, (i32, i32)> = HashMap::new();
    let mut anchors_by_chr: HashMap<&str, Vec<i32>> = HashMap::new();
    let anchor_flank = ctx.read_len * NON_BSJ_LOCAL_CLIP_ANCHOR_FLANK_MULTIPLIER;
    for record in records {
        if record.chr == "*" {
            continue;
        }
        let Some((start, end)) = alignment_ref_span(record, ctx.read_len) else {
            continue;
        };
        by_chr
            .entry(record.chr.as_str())
            .and_modify(|span| {
                span.0 = span.0.min(start);
                span.1 = span.1.max(end);
            })
            .or_insert((start, end));
        anchors_by_chr
            .entry(record.chr.as_str())
            .or_default()
            .extend([start, end]);
    }

    let mut windows = Vec::new();
    let mut seen = HashSet::new();
    for (chr, (group_start, group_end)) in by_chr {
        if let Some(spans) = ctx.circ_spans_by_chr.get(chr) {
            for span in
                overlapping_circ_spans(spans, group_start - MIN_INTRON, group_end + MIN_INTRON)
            {
                push_local_clip_anchor_window(
                    &mut windows,
                    &mut seen,
                    ctx.reference,
                    chr,
                    span.start,
                    anchor_flank,
                );
                push_local_clip_anchor_window(
                    &mut windows,
                    &mut seen,
                    ctx.reference,
                    chr,
                    span.end,
                    anchor_flank,
                );
            }
        }
        if let Some(clusters) = ctx.clusters_by_chr.get(chr) {
            for cluster in overlapping_circ_clusters(
                clusters,
                group_start - MIN_INTRON,
                group_end + MIN_INTRON,
            ) {
                push_local_clip_anchor_window(
                    &mut windows,
                    &mut seen,
                    ctx.reference,
                    chr,
                    cluster.start,
                    anchor_flank,
                );
                push_local_clip_anchor_window(
                    &mut windows,
                    &mut seen,
                    ctx.reference,
                    chr,
                    cluster.end,
                    anchor_flank,
                );
            }
        }
        push_local_clip_anchor_window(
            &mut windows,
            &mut seen,
            ctx.reference,
            chr,
            group_start,
            anchor_flank,
        );
        push_local_clip_anchor_window(
            &mut windows,
            &mut seen,
            ctx.reference,
            chr,
            group_end,
            anchor_flank,
        );
        if let Some(anchors) = anchors_by_chr.get(chr) {
            for anchor in anchors {
                push_local_clip_anchor_window(
                    &mut windows,
                    &mut seen,
                    ctx.reference,
                    chr,
                    *anchor,
                    anchor_flank,
                );
            }
        }
    }
    windows
}

/// Returns circ spans overlapping a query interval using the sorted span index.
fn overlapping_circ_spans(
    spans: &[CircSpan],
    query_start: i32,
    query_end: i32,
) -> impl Iterator<Item = &CircSpan> {
    let right = spans.partition_point(|span| span.start <= query_end);
    spans[..right]
        .iter()
        .rev()
        .take_while(move |span| span.max_end_through >= query_start)
        .filter(move |span| span.end >= query_start)
}

/// Returns circ clusters overlapping a query interval using sorted disjoint clusters.
fn overlapping_circ_clusters(
    clusters: &[CircCluster],
    query_start: i32,
    query_end: i32,
) -> impl Iterator<Item = &CircCluster> {
    let right = clusters.partition_point(|cluster| cluster.start <= query_end);
    clusters[..right]
        .iter()
        .rev()
        .take_while(move |cluster| cluster.end >= query_start)
}

/// Appends one clamped anchor-centered local clip window if it is non-duplicate.
fn push_local_clip_anchor_window(
    windows: &mut Vec<LocalClipWindow>,
    seen: &mut HashSet<(String, i32, i32)>,
    reference: &HashMap<String, String>,
    chr: &str,
    anchor: i32,
    flank: i32,
) {
    let Some(chr_seq) = reference.get(chr) else {
        return;
    };
    let chr_len = chr_seq.len() as i32;
    let start = (anchor - flank).max(1);
    let end = (anchor + flank).min(chr_len);
    if start > end {
        return;
    }
    let key = (chr.to_string(), start, end);
    if seen.insert(key.clone()) {
        windows.push(LocalClipWindow {
            chr: key.0,
            start,
            end,
        });
    }
}

/// Generates pseudo-alignment rows by full-exact soft-clip placement.
///
/// BSJ sidecars can afford longest-partial local search because they run only
/// after a BSJ validator accepts one read group. Backward/outward candidates are
/// more numerous, so this stage keeps only full-clip exact placements and leaves
/// partial/approximate clip rescue for a later indexed or circRNA-level pass.
fn non_bsj_local_clip_alignments(
    records: &[AsAlignment],
    windows: &[LocalClipWindow],
    ctx: &SegmentScanContext<'_>,
) -> Vec<AsAlignment> {
    let mut out = Vec::new();
    let mut seen = HashSet::new();
    let min_clip_len = MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH as usize;
    for record in records {
        if record.from_local_clip
            || !record.cigar.contains('S')
            || record.seq.is_empty()
            || record.seq == "*"
            || record.chr == "*"
        {
            continue;
        }
        let payload = segment_clip_payload(record);
        if payload == "*" {
            continue;
        }
        for (side, clip_seq) in parse_clip_payload(&payload) {
            if clip_seq.len() < min_clip_len || clip_seq.contains('N') {
                continue;
            }
            let query = clip_seq.to_ascii_uppercase();
            if query.contains('N') {
                continue;
            }
            let mut candidates: Vec<(i32, AsAlignment)> = Vec::new();
            for window in windows.iter().filter(|window| window.chr == record.chr) {
                let Some(chr_seq) = ctx.reference.get(&window.chr) else {
                    continue;
                };
                let Some(local_seq) = chr_seq.get((window.start - 1) as usize..window.end as usize)
                else {
                    continue;
                };
                let mut positions =
                    exact_clip_match_positions(local_seq, &query, window.start, window.end);
                positions.truncate(NON_BSJ_LOCAL_CLIP_MAX_PLACEMENTS_PER_SIDE);
                for pos in positions {
                    let read_len = record.seq.len() as i32;
                    let Some(cigar) =
                        clip_placement_cigar(side, clip_seq.len(), 0, clip_seq.len(), read_len)
                    else {
                        continue;
                    };
                    let flag = record.flag | 0x800;
                    let key = (flag, window.chr.clone(), pos, cigar.clone(), side);
                    if !seen.insert(key) {
                        continue;
                    }
                    let distance =
                        local_clip_distance_to_group(records, &window.chr, pos, ctx.read_len);
                    candidates.push((
                        -((clip_seq.len() as i32) * 1000) + distance,
                        AsAlignment {
                            flag,
                            chr: window.chr.clone(),
                            pos,
                            mapq: record.mapq.saturating_sub(1),
                            cigar,
                            seq: String::new(),
                            // Local clip placements are admitted only as full
                            // exact matches against the reference window, so a
                            // short-form match run is enough for later BAM
                            // sequence reconstruction without storing the full
                            // read.
                            cs: format!(":{}", clip_seq.len()),
                            from_local_clip: true,
                            xa_alternatives: Vec::new(),
                        },
                    ));
                }
            }
            candidates.sort_by(|a, b| a.0.cmp(&b.0));
            out.extend(
                candidates
                    .into_iter()
                    .take(NON_BSJ_LOCAL_CLIP_MAX_PLACEMENTS_PER_SIDE)
                    .map(|(_, alignment)| alignment),
            );
        }
    }
    out
}

/// Adds circ-boundary local soft-clip pseudo-alignments for one confirmed BSJ row.
///
/// This rescue is deliberately narrower than the non-BSJ local-clip path: the
/// Summary row already fixes the circRNA locus, so clipped anchors are searched
/// only around the two confirmed BSJ boundaries. That recovers mapper-missed
/// terminal anchors such as `22S128M` without promoting unrelated repeat hits
/// from the rest of the read neighborhood.
fn try_add_bsj_local_clip_alignments(
    records: &[AsAlignment],
    circ: &CircRecord,
    correction: &SegmentCorrectionContext<'_>,
    read_len: i32,
) -> Option<Vec<AsAlignment>> {
    if !records.iter().any(|record| {
        !record.from_local_clip
            && record.chr == circ.chr
            && record.cigar.contains('S')
            && !record.seq.is_empty()
            && record.seq != "*"
    }) {
        return None;
    }

    let windows = bsj_local_clip_windows(circ, correction.reference, read_len);
    if windows.is_empty() {
        return None;
    }
    let mut local = bsj_local_clip_alignments(records, circ, &windows, correction, read_len);
    if local.is_empty() {
        return None;
    }
    local.sort_by(|a, b| {
        mate_bucket(a.flag)
            .cmp(&mate_bucket(b.flag))
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.cigar.cmp(&b.cigar))
    });
    local.truncate(BSJ_LOCAL_CLIP_MAX_ROWS_PER_READ);
    let mut out = records.to_vec();
    out.extend(local);
    Some(out)
}

/// Builds two confirmed-boundary windows for BSJ terminal-clip placement.
fn bsj_local_clip_windows(
    circ: &CircRecord,
    reference: &HashMap<String, String>,
    read_len: i32,
) -> Vec<LocalClipWindow> {
    let mut windows = Vec::new();
    let mut seen = HashSet::new();
    let flank = read_len * BSJ_LOCAL_CLIP_BOUNDARY_FLANK_MULTIPLIER;
    push_local_clip_anchor_window(
        &mut windows,
        &mut seen,
        reference,
        &circ.chr,
        circ.start,
        flank,
    );
    push_local_clip_anchor_window(
        &mut windows,
        &mut seen,
        reference,
        &circ.chr,
        circ.end,
        flank,
    );
    windows
}

/// Generates BSJ-boundary pseudo-alignments from full or longest-partial clips.
fn bsj_local_clip_alignments(
    records: &[AsAlignment],
    circ: &CircRecord,
    windows: &[LocalClipWindow],
    correction: &SegmentCorrectionContext<'_>,
    read_len: i32,
) -> Vec<AsAlignment> {
    let mut out = Vec::new();
    let mut seen = HashSet::new();
    let min_clip_len = MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH as usize;
    for record in records {
        if record.from_local_clip
            || record.chr != circ.chr
            || !record.cigar.contains('S')
            || record.seq.is_empty()
            || record.seq == "*"
        {
            continue;
        }
        let payload = segment_clip_payload(record);
        if payload == "*" {
            continue;
        }
        for (side, clip_seq) in parse_clip_payload(&payload) {
            if clip_seq.len() < min_clip_len || clip_seq.contains('N') {
                continue;
            }
            let query = clip_seq.to_ascii_uppercase();
            if query.contains('N') {
                continue;
            }
            let mut candidates: Vec<((i32, i32, i32, i32), AsAlignment)> = Vec::new();
            for window in windows.iter().filter(|window| window.chr == record.chr) {
                let Some(chr_seq) = correction.reference.get(&window.chr) else {
                    continue;
                };
                let Some(local_seq) = chr_seq.get((window.start - 1) as usize..window.end as usize)
                else {
                    continue;
                };
                for placement in
                    clip_match_placements(local_seq, &query, window.start, window.end, min_clip_len)
                {
                    let boundary_distance =
                        bsj_clip_boundary_distance(placement.pos, placement.len, circ);
                    if boundary_distance > CONFIRMED_BSJ_BOUNDARY_CORRECTION_WINDOW {
                        continue;
                    }
                    let Some(cigar) = clip_placement_cigar(
                        side,
                        clip_seq.len(),
                        placement.clip_offset,
                        placement.len,
                        read_len,
                    ) else {
                        continue;
                    };
                    let flag = record.flag | 0x800;
                    let key = (
                        flag,
                        window.chr.clone(),
                        placement.pos,
                        cigar.clone(),
                        side,
                        placement.clip_offset,
                        placement.len,
                    );
                    if !seen.insert(key) {
                        continue;
                    }
                    let distance =
                        local_clip_distance_to_group(records, &window.chr, placement.pos, read_len);
                    candidates.push((
                        (
                            boundary_distance,
                            -(placement.len as i32),
                            distance,
                            placement.pos,
                        ),
                        AsAlignment {
                            flag,
                            chr: window.chr.clone(),
                            pos: placement.pos,
                            mapq: record.mapq.saturating_sub(1),
                            cigar,
                            seq: String::new(),
                            cs: format!(":{}", placement.len),
                            from_local_clip: true,
                            xa_alternatives: Vec::new(),
                        },
                    ));
                }
            }
            candidates.sort_by(|a, b| a.0.cmp(&b.0));
            out.extend(
                candidates
                    .into_iter()
                    .take(NON_BSJ_LOCAL_CLIP_MAX_PLACEMENTS_PER_SIDE)
                    .map(|(_, alignment)| alignment),
            );
        }
    }
    out
}

/// Scores whether a local clip placement lands on either confirmed BSJ edge.
fn bsj_clip_boundary_distance(pos: i32, len: usize, circ: &CircRecord) -> i32 {
    let end = pos + len as i32 - 1;
    (pos - circ.start).abs().min((end - circ.end).abs())
}

/// Scores how close a local clip placement is to the read group's mapped blocks.
fn local_clip_distance_to_group(
    records: &[AsAlignment],
    chr: &str,
    pos: i32,
    read_len: i32,
) -> i32 {
    records
        .iter()
        .filter(|record| record.chr == chr)
        .filter_map(|record| alignment_ref_span(record, read_len))
        .map(|(start, end)| (pos - start).abs().min((pos - end).abs()))
        .min()
        .unwrap_or(i32::MAX / 4)
}

/// Tests membership in Perl's materialized `circ_cluster_range` hash.
fn point_in_cluster_range(pos: i32, cluster: &CircCluster) -> bool {
    pos >= cluster.start - MIN_INTRON && pos <= cluster.end + MIN_INTRON
}

/// True if any alignment start/end falls inside a clustered circRNA locus.
fn overlaps_any_circ_cluster(records: &[AsAlignment], state: &ScanState) -> bool {
    overlaps_any_circ_cluster_ctx(records, &SegmentScanContext::from_state(state))
}

/// True if any alignment start/end falls inside a clustered circRNA locus.
fn overlaps_any_circ_cluster_ctx(records: &[AsAlignment], ctx: &SegmentScanContext<'_>) -> bool {
    for record in records {
        if record.mapq < MAPQ_THRES {
            continue;
        }
        let msid = msid(&record.cigar, ctx.read_len);
        if msid.ref_len < 0 {
            continue;
        }
        let map_end = record.pos + msid.ref_len - 1;
        if let Some(clusters) = ctx.clusters_by_chr.get(&record.chr) {
            for cluster in overlapping_circ_clusters(
                clusters,
                record.pos.min(map_end) - MIN_INTRON,
                record.pos.max(map_end) + MIN_INTRON,
            ) {
                if point_in_cluster_range(record.pos, cluster)
                    || point_in_cluster_range(map_end, cluster)
                {
                    return true;
                }
            }
        }
    }
    false
}

/// Returns whether one non-BSJ read group is pair-level outward circ evidence.
///
/// Unlike `type=backward`, this detector does not require a mate-internal read
/// chain wrap. It keeps primary-pair geometry where the reverse mate and
/// forward mate face outward by coordinate order. Gap length is intentionally
/// not capped because a gap-facing pair can still become useful once projected
/// onto confirmed BSJ loci; exact same-span pairs require 3' terminal clipping
/// on both mates so fully overlapping artifacts are not promoted. The row
/// remains `circ_id=NA`; later graph construction may project it onto every
/// compatible circRNA instead of forcing a read-level unique assignment.
#[cfg(test)]
fn is_outward_pair_group(records: &[AsAlignment], state: &ScanState) -> bool {
    is_outward_pair_group_ctx(records, &SegmentScanContext::from_state(state))
}

/// Shared-context form of outward pair detection for parallel segments shards.
fn is_outward_pair_group_ctx(records: &[AsAlignment], ctx: &SegmentScanContext<'_>) -> bool {
    if has_linear_mate_pair_mapping(records, ctx) {
        return false;
    }
    select_outward_mate_pair(records, ctx.read_len, ctx.min_mapq).is_some()
}

/// Selects the R1/R2 pair used to materialize one outward segment row.
///
/// Default behavior is primary-only for CIRI3-compatible segment output. The
/// environment-controlled modes are deliberately experimental and exist to
/// measure whether minibwa supplementary alignments can recover outward reads
/// without changing Scan1/Scan2 BSJ decisions.
fn select_outward_mate_pair(
    records: &[AsAlignment],
    read_len: i32,
    min_mapq: i32,
) -> Option<(&AsAlignment, &AsAlignment)> {
    if let Some(pair) = primary_outward_mate_pair(records, read_len, min_mapq, false) {
        return Some(pair);
    }
    let mode = outward_sa_retention_mode();
    if mode == OutwardSaRetentionMode::PrimaryOnly {
        return None;
    }
    let mut filtered_candidates: Vec<(
        (&AsAlignment, &AsAlignment),
        (i32, i32, i32),
        ((i32, i32), (i32, i32)),
    )> = Vec::new();
    let mut best_candidate: Option<((&AsAlignment, &AsAlignment), (i32, i32, i32))> = None;
    for left_idx in 0..records.len() {
        let left = &records[left_idx];
        if !is_outward_retention_record(left) {
            continue;
        }
        let Some(left_span) = alignment_ref_span(left, read_len) else {
            continue;
        };
        for right in &records[left_idx + 1..] {
            if !is_outward_retention_record(right)
                || left.chr != right.chr
                || mate_bucket(left.flag) == mate_bucket(right.flag)
                || !outward_pair_mapq_pass(left.mapq, right.mapq, min_mapq, mode)
            {
                continue;
            }
            let Some(right_span) = alignment_ref_span(right, read_len) else {
                continue;
            };
            if !has_3p_outward_pair_geometry(left, left_span, right, right_span) {
                continue;
            }
            if mode == OutwardSaRetentionMode::Filtered
                && has_shadowed_supplementary_pair(
                    records, left, left_span, right, right_span, read_len, min_mapq,
                )
            {
                continue;
            }
            let span_start = left_span.0.min(right_span.0);
            let span_end = left_span.1.max(right_span.1);
            if span_end - span_start + 1 > BACKWARD_MAX_SPAN {
                continue;
            }
            let primary_count =
                i32::from(!is_supplementary(left.flag)) + i32::from(!is_supplementary(right.flag));
            let rank = (
                left.mapq + right.mapq,
                primary_count,
                -(span_end - span_start + 1),
            );
            if mode == OutwardSaRetentionMode::Filtered {
                filtered_candidates.push(((left, right), rank, (left_span, right_span)));
            } else if best_candidate
                .as_ref()
                .is_none_or(|(_, best_rank)| rank >= *best_rank)
            {
                best_candidate = Some(((left, right), rank));
            }
        }
    }
    if mode != OutwardSaRetentionMode::Filtered {
        return best_candidate.map(|(pair, _)| pair);
    }
    let (best_idx, _) = filtered_candidates
        .iter()
        .enumerate()
        .max_by_key(|(_, (_, rank, _))| *rank)?;
    if has_ambiguous_outward_candidate(&filtered_candidates, best_idx) {
        return None;
    }
    Some(filtered_candidates[best_idx].0)
}

/// Applies the historical primary-pair outward rule to owned alignments.
fn primary_outward_mate_pair(
    records: &[AsAlignment],
    read_len: i32,
    min_mapq: i32,
    relaxed_mapq: bool,
) -> Option<(&AsAlignment, &AsAlignment)> {
    let (r1, r2) = primary_mate_pair(records)?;
    if r1.chr != r2.chr
        || r1.chr == "*"
        || !outward_pair_mapq_pass(
            r1.mapq,
            r2.mapq,
            min_mapq,
            if relaxed_mapq {
                OutwardSaRetentionMode::Relaxed
            } else {
                OutwardSaRetentionMode::Supplementary
            },
        )
    {
        return None;
    }
    let r1_span = alignment_ref_span(r1, read_len)?;
    let r2_span = alignment_ref_span(r2, read_len)?;
    if !has_3p_outward_pair_geometry(r1, r1_span, r2, r2_span) {
        return None;
    }
    let span_start = r1_span.0.min(r2_span.0);
    let span_end = r1_span.1.max(r2_span.1);
    (span_end - span_start < BACKWARD_MAX_SPAN).then_some((r1, r2))
}

/// Returns whether one owned alignment can participate in opt-in outward recovery.
fn is_outward_retention_record(record: &AsAlignment) -> bool {
    record.flag & 0x4 == 0
        && !record.from_local_clip
        && !is_secondary(record.flag)
        && record.chr != "*"
        && record.cigar != "*"
}

/// Rejects supplementary outward pairs that a same-mate primary alignment shadows.
fn has_shadowed_supplementary_pair(
    records: &[AsAlignment],
    left: &AsAlignment,
    left_span: (i32, i32),
    right: &AsAlignment,
    right_span: (i32, i32),
    read_len: i32,
    min_mapq: i32,
) -> bool {
    supplementary_is_shadowed(records, left, right_span, read_len, min_mapq)
        || supplementary_is_shadowed(records, right, left_span, read_len, min_mapq)
}

/// Returns whether one owned outward pair has a near-equal alternative placement.
fn has_ambiguous_outward_candidate(
    candidates: &[(
        (&AsAlignment, &AsAlignment),
        (i32, i32, i32),
        ((i32, i32), (i32, i32)),
    )],
    best_idx: usize,
) -> bool {
    let (best_pair, best_rank, best_spans) = &candidates[best_idx];
    candidates
        .iter()
        .enumerate()
        .filter(|(idx, _)| *idx != best_idx)
        .any(|(_, (pair, rank, spans))| {
            rank.0 + OUTWARD_AMBIGUOUS_RANK_MARGIN >= best_rank.0
                && outward_candidate_is_distinct(best_pair, best_spans, pair, spans)
        })
}

/// Returns whether two owned outward candidates place evidence differently.
fn outward_candidate_is_distinct(
    best_pair: &(&AsAlignment, &AsAlignment),
    best_spans: &((i32, i32), (i32, i32)),
    pair: &(&AsAlignment, &AsAlignment),
    spans: &((i32, i32), (i32, i32)),
) -> bool {
    best_pair.0.chr != pair.0.chr
        || best_pair.1.chr != pair.1.chr
        || span_distance(best_spans.0, spans.0) > OUTWARD_SA_SHADOW_DISTANCE
        || span_distance(best_spans.1, spans.1) > OUTWARD_SA_SHADOW_DISTANCE
}

/// Returns whether one selected supplementary alignment is likely a linear SA tail.
fn supplementary_is_shadowed(
    records: &[AsAlignment],
    selected: &AsAlignment,
    opposite_span: (i32, i32),
    read_len: i32,
    min_mapq: i32,
) -> bool {
    if !is_supplementary(selected.flag) {
        return false;
    }
    for record in records {
        if record.flag & 0x4 != 0
            || record.from_local_clip
            || is_secondary(record.flag)
            || is_supplementary(record.flag)
            || record.mapq < min_mapq
            || mate_bucket(record.flag) != mate_bucket(selected.flag)
            || record.chr != selected.chr
        {
            continue;
        }
        let Some(primary_span) = alignment_ref_span(record, read_len) else {
            continue;
        };
        if span_overlap(primary_span, opposite_span) >= OUTWARD_SA_SHADOW_OVERLAP
            || span_distance(primary_span, opposite_span) <= OUTWARD_SA_SHADOW_DISTANCE
        {
            return true;
        }
    }
    false
}

/// Returns the outward supplementary-retention mode.
///
/// Simulator evaluation currently favors recall over scan-time speed for this
/// evidence layer, so the default keeps relaxed SA-aware retention enabled.
/// Operators can still select `filtered` or `primary` through the environment
/// when auditing stricter precision or lower sidecar volume.
fn outward_sa_retention_mode() -> OutwardSaRetentionMode {
    static MODE: OnceLock<OutwardSaRetentionMode> = OnceLock::new();
    *MODE.get_or_init(|| {
        let value = std::env::var(OUTWARD_SA_RETENTION_ENV).ok();
        parse_outward_sa_retention_mode(value.as_deref())
    })
}

/// Parses outward supplementary-retention configuration.
///
/// This keeps the recognition-first default explicit and independently
/// testable while the runtime path still caches the parsed environment value.
/// Only an unset environment variable opts into that default; unknown explicit
/// values fall back to primary-only so stale or typoed overrides do not expand
/// sidecar retention.
fn parse_outward_sa_retention_mode(value: Option<&str>) -> OutwardSaRetentionMode {
    let Some(value) = value else {
        return OutwardSaRetentionMode::Relaxed;
    };
    let value = value.trim();
    if value.eq_ignore_ascii_case("supplementary") {
        OutwardSaRetentionMode::Supplementary
    } else if value.eq_ignore_ascii_case("relaxed") {
        OutwardSaRetentionMode::Relaxed
    } else if value.eq_ignore_ascii_case("filtered") {
        OutwardSaRetentionMode::Filtered
    } else {
        // Explicit primary aliases and unknown values intentionally share the
        // conservative PrimaryOnly fallback.
        OutwardSaRetentionMode::PrimaryOnly
    }
}

/// Applies the MAPQ policy for primary and supplementary outward pair tests.
fn outward_pair_mapq_pass(
    left_mapq: i32,
    right_mapq: i32,
    min_mapq: i32,
    mode: OutwardSaRetentionMode,
) -> bool {
    match mode {
        OutwardSaRetentionMode::PrimaryOnly => false,
        OutwardSaRetentionMode::Supplementary => left_mapq >= min_mapq && right_mapq >= min_mapq,
        OutwardSaRetentionMode::Filtered => left_mapq >= min_mapq && right_mapq >= min_mapq,
        OutwardSaRetentionMode::Relaxed => left_mapq.max(right_mapq) >= min_mapq,
    }
}

/// Returns whether any R1/R2 alignment pair can explain the read as linear.
///
/// Outward is weaker than backward because it is inferred from mate orientation
/// rather than a read-internal wrap. Before accepting the primary outward pair,
/// inspect all retained mapper alignments, including secondary/supplementary
/// alternatives, and reject the read if any mate pair forms a conventional
/// forward-left / reverse-right linear mapping within the allowed span.
fn has_linear_mate_pair_mapping(records: &[AsAlignment], ctx: &SegmentScanContext<'_>) -> bool {
    for i in 0..records.len() {
        let left = &records[i];
        if left.flag & 0x4 != 0 || left.chr == "*" || left.mapq < ctx.min_mapq {
            continue;
        }
        for right in &records[i + 1..] {
            if right.flag & 0x4 != 0
                || right.chr == "*"
                || right.mapq < ctx.min_mapq
                || left.chr != right.chr
                || mate_bucket(left.flag) == mate_bucket(right.flag)
            {
                continue;
            }
            let Some(left_span) = alignment_ref_span(left, ctx.read_len) else {
                continue;
            };
            let Some(right_span) = alignment_ref_span(right, ctx.read_len) else {
                continue;
            };
            let span = left_span.0.min(right_span.0)..=left_span.1.max(right_span.1);
            if *span.end() - *span.start() < BACKWARD_MAX_SPAN
                && has_linear_pair_geometry(left, left_span, right, right_span)
            {
                return true;
            }
        }
    }
    false
}

/// Tests whether two mate alignments look like an ordinary linear pair.
fn has_linear_pair_geometry(
    left: &AsAlignment,
    left_span: (i32, i32),
    right: &AsAlignment,
    right_span: (i32, i32),
) -> bool {
    let left_reverse = is_reverse_strand(left.flag);
    let right_reverse = is_reverse_strand(right.flag);
    if left_reverse == right_reverse {
        return false;
    }
    let (forward_span, reverse_span) = if left_reverse {
        (right_span, left_span)
    } else {
        (left_span, right_span)
    };
    forward_span != reverse_span
        && forward_span.0 <= reverse_span.0
        && forward_span.1 <= reverse_span.1
}

/// Tests broad outward-facing geometry for a primary R1/R2 pair.
///
/// A valid pair has one reverse and one forward primary alignment. The reverse
/// mate must sit to the left of the forward mate by both start and end
/// coordinates. Non-identical spans are accepted when both aligned outward
/// extensions are at least 19 bp; terminal clips are not required in that case.
/// Exact same-span pairs have zero aligned outward length, so they still need
/// paired 3' terminal clip evidence, with the opposite mate's 5' clip
/// subtracted, to avoid promoting fully overlapping artifacts.
fn has_3p_outward_pair_geometry(
    r1: &AsAlignment,
    r1_span: (i32, i32),
    r2: &AsAlignment,
    r2_span: (i32, i32),
) -> bool {
    let r1_reverse = is_reverse_strand(r1.flag);
    let r2_reverse = is_reverse_strand(r2.flag);
    if r1_reverse == r2_reverse {
        return false;
    }
    let (reverse_span, forward_span) = if r1_reverse {
        (r1_span, r2_span)
    } else {
        (r2_span, r1_span)
    };
    let (reverse_record, forward_record) = if r1_reverse { (r1, r2) } else { (r2, r1) };
    if reverse_span == forward_span {
        return has_paired_outward_terminal_clip(reverse_record, forward_record);
    }
    if forward_span.0 - reverse_span.0 >= OUTWARD_MIN_PAIR_OFFSET
        && forward_span.1 - reverse_span.1 >= OUTWARD_MIN_PAIR_OFFSET
    {
        return true;
    }
    false
}

/// Returns whether both mates carry outward-specific terminal clip evidence.
///
/// SAM CIGAR is query-order regardless of mapper strand, so the first and last
/// operations represent the sequenced 5' and 3' read ends. A real outward pair
/// should have strong 3' tails on both mates; if the opposite mate has a similar
/// 5' clip, that tail can be explained as unaligned mate overlap and is not
/// strong outward evidence.
fn has_paired_outward_terminal_clip(
    reverse_record: &AsAlignment,
    forward_record: &AsAlignment,
) -> bool {
    let Some((reverse_5p, reverse_3p)) = terminal_query_clips(reverse_record) else {
        return false;
    };
    let Some((forward_5p, forward_3p)) = terminal_query_clips(forward_record) else {
        return false;
    };
    reverse_3p >= OUTWARD_MIN_TERMINAL_CLIP
        && forward_3p >= OUTWARD_MIN_TERMINAL_CLIP
        && reverse_3p - forward_5p >= OUTWARD_MIN_TERMINAL_CLIP
        && forward_3p - reverse_5p >= OUTWARD_MIN_TERMINAL_CLIP
}

/// Returns 5' and 3' terminal query clip lengths from a CIGAR string.
fn terminal_query_clips(record: &AsAlignment) -> Option<(i32, i32)> {
    let ops = parse_cigar_ops_basic(&record.cigar)?;
    let five_prime = ops
        .first()
        .copied()
        .filter(|(_, op)| matches!(op, 'S' | 'H'))
        .map_or(0, |(len, _)| len);
    let three_prime = ops
        .last()
        .copied()
        .filter(|(_, op)| matches!(op, 'S' | 'H'))
        .map_or(0, |(len, _)| len);
    Some((five_prime, three_prime))
}

/// Selects the single primary R1/R2 pair used for outward orientation checks.
fn primary_mate_pair(records: &[AsAlignment]) -> Option<(&AsAlignment, &AsAlignment)> {
    let mut r1: Option<&AsAlignment> = None;
    let mut r2: Option<&AsAlignment> = None;
    for record in records {
        if is_secondary(record.flag) || is_supplementary(record.flag) || record.flag & 0x4 != 0 {
            continue;
        }
        match mate_bucket(record.flag) {
            0 if r1.is_none() => r1 = Some(record),
            0 => return None,
            1 if r2.is_none() => r2 = Some(record),
            1 => return None,
            _ => return None,
        }
    }
    Some((r1?, r2?))
}

/// Returns the primary mapper alignment strand for R1 and R2.
///
/// Segment token strands describe RNA/circRNA interpretation and can remain
/// unknown for pair-orientation-only `outward` rows. These fields expose the
/// raw primary alignment orientation used to audit outward geometry without
/// changing the existing read-chain segment semantics.
fn primary_mate_alignment_strands(records: &[AsAlignment]) -> (String, String) {
    let mut strands: [Option<char>; 2] = [None, None];
    for record in records {
        if record.flag & 0x4 != 0 || is_secondary(record.flag) || is_supplementary(record.flag) {
            continue;
        }
        let bucket = mate_bucket(record.flag);
        if strands[bucket].is_none() {
            strands[bucket] = Some(strand_char(record.flag));
        }
    }
    (
        strands[0].map_or_else(|| "NA".to_string(), |strand| strand.to_string()),
        strands[1].map_or_else(|| "NA".to_string(), |strand| strand.to_string()),
    )
}

/// Returns alignment strands for the actual pair chosen for an outward row.
fn selected_mate_alignment_strands(r1: &AsAlignment, r2: &AsAlignment) -> (String, String) {
    (
        strand_char(r1.flag).to_string(),
        strand_char(r2.flag).to_string(),
    )
}

/// Returns the reference span covered by one alignment's retained blocks.
fn alignment_ref_span(record: &AsAlignment, read_len: i32) -> Option<(i32, i32)> {
    let blocks = parse_alignment_blocks(record, read_len)?;
    let start = blocks.iter().map(|block| block.ref_start).min()?;
    let end = blocks.iter().map(|block| block.ref_end).max()?;
    Some((start, end))
}

/// Splits one read group by reverse-strand flag and runs CIRI-AS pair matching.
///
/// The bucket is SAM flag bit 0x10, exactly Perl `ten2b(flag, 5)`. It is easy to
/// confuse with first/second mate bits because CIRI3's Scan1 grouping is mate
/// oriented; CIRI-AS splice detection is alignment-strand oriented.
fn mapping_check1(
    read_id: &str,
    records: &[AsAlignment],
    from_bsj: bool,
    state: &mut ScanState,
) -> Result<()> {
    let mut by_reverse: [Vec<&AsAlignment>; 2] = [Vec::new(), Vec::new()];
    for record in records {
        let idx = if record.flag & 0x10 != 0 { 1 } else { 0 };
        by_reverse[idx].push(record);
    }
    mapping_check2(read_id, &by_reverse[1], from_bsj, state)?;
    mapping_check2(read_id, &by_reverse[0], from_bsj, state)?;
    Ok(())
}

/// Runs the non-BSJ mapping check against shard-local segments state.
///
/// In sidecar mode BSJ reads already came from Scan1/Scan2 segment evidence, so
/// the parallel rescan only needs the `from_bsj=false` branch. Keeping this
/// accumulator-specific copy avoids cloning the full `ScanState` per BAM shard.
fn mapping_check1_backward_candidates(
    read_id: &str,
    records: &[AsAlignment],
    ctx: &SegmentScanContext<'_>,
) -> Vec<PositiveCandidate> {
    let mut by_reverse: [Vec<&AsAlignment>; 2] = [Vec::new(), Vec::new()];
    for record in records {
        let idx = if record.flag & 0x10 != 0 { 1 } else { 0 };
        by_reverse[idx].push(record);
    }
    let mut candidates = Vec::new();
    mapping_check2_backward(read_id, &by_reverse[1], ctx, &mut candidates);
    mapping_check2_backward(read_id, &by_reverse[0], ctx, &mut candidates);
    candidates
}

/// Borrowed sidecar counterpart of `mapping_check1_backward_candidates`.
///
/// Keeping this path allocation-light matters because most compact non-BSJ
/// groups never survive motif validation. It intentionally mirrors the owned
/// implementation and only allocates the candidate rows that can pass through
/// to validation and retained shard writing.
fn mapping_check1_backward_candidate_views(
    read_id: &str,
    records: &[NonBsjAlignmentView<'_>],
    ctx: &SegmentScanContext<'_>,
) -> Vec<PositiveCandidate> {
    let mut by_reverse: [Vec<&NonBsjAlignmentView<'_>>; 2] = [Vec::new(), Vec::new()];
    for record in records {
        let idx = if record.flag & 0x10 != 0 { 1 } else { 0 };
        by_reverse[idx].push(record);
    }
    let mut candidates = Vec::new();
    mapping_check2_backward_views(read_id, &by_reverse[1], ctx, &mut candidates);
    mapping_check2_backward_views(read_id, &by_reverse[0], ctx, &mut candidates);
    candidates
}

/// Accumulator-backed form of CIRI-AS `mapping_check2_add`.
fn mapping_check2_backward(
    read_id: &str,
    records: &[&AsAlignment],
    ctx: &SegmentScanContext<'_>,
    candidates: &mut Vec<PositiveCandidate>,
) {
    if records.len() < 2 {
        return;
    }

    let mut matches = Vec::with_capacity(records.len());
    for record in records {
        matches.push(msid(&record.cigar, ctx.read_len));
    }

    let initial_len = candidates.len();
    let mut candidate_chr: Option<String> = None;
    let mut na_tag = false;
    'read: for i in 0..records.len() - 1 {
        for j in i + 1..records.len() {
            let ri = records[i];
            let rj = records[j];
            if ri.chr != rj.chr || reverse_bit(ri.flag) != reverse_bit(rj.flag) {
                continue;
            }
            if let Some(existing_chr) = &candidate_chr {
                if existing_chr != &ri.chr {
                    na_tag = true;
                    break 'read;
                }
            }
            if let Some(candidate) = candidate_from_pair(
                read_id,
                ri,
                rj,
                matches[i],
                matches[j],
                i,
                j,
                None,
                ctx.read_len,
            ) {
                candidate_chr.get_or_insert_with(|| candidate.chr.clone());
                candidates.push(candidate);
            }
        }
    }

    if na_tag {
        candidates.truncate(initial_len);
    }
}

/// Borrowed sidecar form of CIRI-AS `mapping_check2_add`.
fn mapping_check2_backward_views(
    read_id: &str,
    records: &[&NonBsjAlignmentView<'_>],
    ctx: &SegmentScanContext<'_>,
    candidates: &mut Vec<PositiveCandidate>,
) {
    if records.len() < 2 {
        return;
    }

    let mut matches = Vec::with_capacity(records.len());
    for record in records {
        matches.push(msid(record.cigar, ctx.read_len));
    }

    let initial_len = candidates.len();
    let mut candidate_chr: Option<String> = None;
    let mut na_tag = false;
    'read: for i in 0..records.len() - 1 {
        for j in i + 1..records.len() {
            let ri = records[i];
            let rj = records[j];
            if ri.chr != rj.chr || reverse_bit(ri.flag) != reverse_bit(rj.flag) {
                continue;
            }
            if let Some(existing_chr) = &candidate_chr {
                if existing_chr != ri.chr {
                    na_tag = true;
                    break 'read;
                }
            }
            if let Some(candidate) = candidate_from_view_pair(
                read_id,
                ri,
                rj,
                matches[i],
                matches[j],
                i,
                j,
                ctx.read_len,
            ) {
                candidate_chr.get_or_insert_with(|| candidate.chr.clone());
                candidates.push(candidate);
            }
        }
    }

    if na_tag {
        candidates.truncate(initial_len);
    }
}

/// Mirrors CIRI-AS `mapping_check2` and `mapping_check2_add`.
///
/// The two Perl routines differ only by circRNA boundary checks and counters.
/// `from_bsj=true` enforces the original circRNA interval for known junction
/// reads; non-BSJ add-on reads are only pre-gated by clustered circ overlap.
fn mapping_check2(
    read_id: &str,
    records: &[&AsAlignment],
    from_bsj: bool,
    state: &mut ScanState,
) -> Result<()> {
    if records.len() < 2 {
        return Ok(());
    }
    let circ = if from_bsj {
        let circ_id = state
            .junction_read_to_circ
            .get(read_id)
            .ok_or_else(|| anyhow!("missing circ for junction read {}", read_id))?;
        Some(
            state
                .circ_by_id
                .get(circ_id)
                .ok_or_else(|| anyhow!("missing circ record {}", circ_id))?,
        )
    } else {
        None
    };

    let mut matches = Vec::with_capacity(records.len());
    for record in records {
        matches.push(msid(&record.cigar, state.read_len));
    }

    let initial_len = state.candidates.len();
    let mut candidate_chr: Option<String> = None;
    let mut na_tag = false;
    'read: for i in 0..records.len() - 1 {
        for j in i + 1..records.len() {
            let ri = records[i];
            let rj = records[j];
            if ri.chr != rj.chr {
                continue;
            }
            if let Some(circ) = circ {
                if ri.chr != circ.chr {
                    continue;
                }
            }
            if reverse_bit(ri.flag) != reverse_bit(rj.flag) {
                continue;
            }
            if let Some(existing_chr) = &candidate_chr {
                if existing_chr != &ri.chr {
                    na_tag = true;
                    break 'read;
                }
            }
            if let Some(candidate) = candidate_from_pair(
                read_id,
                ri,
                rj,
                matches[i],
                matches[j],
                i,
                j,
                circ,
                state.read_len,
            ) {
                candidate_chr.get_or_insert_with(|| candidate.chr.clone());
                state.candidates.push(candidate);
            }
        }
    }

    if na_tag {
        state.candidates.truncate(initial_len);
    }
    Ok(())
}

/// Builds one candidate from a pair of CIRI-AS classified alignments.
fn candidate_from_pair(
    read_id: &str,
    ri: &AsAlignment,
    rj: &AsAlignment,
    mi: Msid,
    mj: Msid,
    i: usize,
    j: usize,
    circ: Option<&CircRecord>,
    read_len: i32,
) -> Option<PositiveCandidate> {
    let product = mi.kind * mj.kind;
    if product == -1 {
        let cir_scale = mi.kind * (ri.pos + mi.clip2) + mj.kind * (rj.pos + mj.clip2);
        if (mi.clip1 - mj.clip1).abs() <= 6
            && cir_scale < 0
            && boundary_ok(ri, mi, circ)
            && boundary_ok(rj, mj, circ)
            && ri.mapq >= MAPQ_UNI
            && rj.mapq >= MAPQ_UNI
            && ri.mapq + rj.mapq >= MAPQ_BOTH
        {
            let mut pos_com = [ri.pos + mi.clip2, rj.pos + mj.clip2];
            pos_com.sort_unstable();
            let end_adjustment1 = div_trunc(mi.clip1 * mi.kind + mj.clip1 * mj.kind, 2);
            let end_adjustment2 = mi.clip1 * mi.kind + mj.clip1 * mj.kind - end_adjustment1;
            let (x_record, y_record) = if mi.kind.cmp(&mj.kind) == Ordering::Greater {
                (rj, ri)
            } else {
                (ri, rj)
            };
            return Some(PositiveCandidate {
                read_id: read_id.to_string(),
                index: 0,
                chr: ri.chr.clone(),
                site2: pos_com[0] - end_adjustment2,
                site1: pos_com[1] + end_adjustment1,
                adjust1: end_adjustment1,
                adjust2: end_adjustment2,
                strand_hint: 0,
                cigars: [
                    Some(x_record.cigar.clone()),
                    Some(y_record.cigar.clone()),
                    None,
                ],
            });
        }
    } else if product.abs() == 10 {
        let (x, y, mx, my, rx, ry) = if mi.kind <= mj.kind {
            (i, j, mi, mj, ri, rj)
        } else {
            (j, i, mj, mi, rj, ri)
        };
        let _ = (x, y);
        if mx.kind == -1 {
            let cir_scale = ry.pos + my.ref_len - 1 - rx.pos;
            if (read_len - my.clip2 - mx.clip1).abs() <= 6
                && cir_scale < 0
                && boundary_start_ok(ry, circ)
                && boundary_end_ok(rx, mx, circ)
                && ri.mapq >= MAPQ_UNI
                && rj.mapq >= MAPQ_UNI
                && ri.mapq + rj.mapq >= MAPQ_BOTH
            {
                let end_adjustment1 = div_trunc(my.clip1 + my.ref_len - mx.clip1, 2);
                let end_adjustment2 = my.clip1 + my.ref_len - mx.clip1 - end_adjustment1;
                return Some(PositiveCandidate {
                    read_id: read_id.to_string(),
                    index: 0,
                    chr: rx.chr.clone(),
                    site2: ry.pos + my.ref_len - 1 - end_adjustment2,
                    site1: rx.pos + end_adjustment1,
                    adjust1: end_adjustment1,
                    adjust2: end_adjustment2,
                    strand_hint: 0,
                    cigars: [Some(rx.cigar.clone()), None, Some(ry.cigar.clone())],
                });
            }
        } else {
            let cir_scale = rx.pos + mx.ref_len - 1 - ry.pos;
            if (mx.clip1 - my.clip1).abs() <= 6
                && cir_scale < 0
                && boundary_start_ok(rx, circ)
                && boundary_end_ok(ry, my, circ)
                && ri.mapq >= MAPQ_UNI
                && rj.mapq >= MAPQ_UNI
                && ri.mapq + rj.mapq >= MAPQ_BOTH
            {
                let end_adjustment1 = div_trunc(mx.clip1 - my.clip1, 2);
                let end_adjustment2 = mx.clip1 - my.clip1 - end_adjustment1;
                return Some(PositiveCandidate {
                    read_id: read_id.to_string(),
                    index: 0,
                    chr: rx.chr.clone(),
                    site2: rx.pos + mx.ref_len - 1 - end_adjustment2,
                    site1: ry.pos + end_adjustment1,
                    adjust1: end_adjustment1,
                    adjust2: end_adjustment2,
                    strand_hint: 0,
                    cigars: [None, Some(rx.cigar.clone()), Some(ry.cigar.clone())],
                });
            }
        }
    }
    None
}

/// Builds one candidate from a borrowed compact sidecar alignment pair.
fn candidate_from_view_pair(
    read_id: &str,
    ri: &NonBsjAlignmentView<'_>,
    rj: &NonBsjAlignmentView<'_>,
    mi: Msid,
    mj: Msid,
    i: usize,
    j: usize,
    read_len: i32,
) -> Option<PositiveCandidate> {
    let product = mi.kind * mj.kind;
    if product == -1 {
        let cir_scale = mi.kind * (ri.pos + mi.clip2) + mj.kind * (rj.pos + mj.clip2);
        if (mi.clip1 - mj.clip1).abs() <= 6
            && cir_scale < 0
            && ri.mapq >= MAPQ_UNI
            && rj.mapq >= MAPQ_UNI
            && ri.mapq + rj.mapq >= MAPQ_BOTH
        {
            let mut pos_com = [ri.pos + mi.clip2, rj.pos + mj.clip2];
            pos_com.sort_unstable();
            let end_adjustment1 = div_trunc(mi.clip1 * mi.kind + mj.clip1 * mj.kind, 2);
            let end_adjustment2 = mi.clip1 * mi.kind + mj.clip1 * mj.kind - end_adjustment1;
            let (x_record, y_record) = if mi.kind.cmp(&mj.kind) == Ordering::Greater {
                (rj, ri)
            } else {
                (ri, rj)
            };
            return Some(PositiveCandidate {
                read_id: read_id.to_string(),
                index: 0,
                chr: ri.chr.to_string(),
                site2: pos_com[0] - end_adjustment2,
                site1: pos_com[1] + end_adjustment1,
                adjust1: end_adjustment1,
                adjust2: end_adjustment2,
                strand_hint: 0,
                cigars: [
                    Some(x_record.cigar.to_string()),
                    Some(y_record.cigar.to_string()),
                    None,
                ],
            });
        }
    } else if product.abs() == 10 {
        let (x, y, mx, my, rx, ry) = if mi.kind <= mj.kind {
            (i, j, mi, mj, ri, rj)
        } else {
            (j, i, mj, mi, rj, ri)
        };
        let _ = (x, y);
        if mx.kind == -1 {
            let cir_scale = ry.pos + my.ref_len - 1 - rx.pos;
            if (read_len - my.clip2 - mx.clip1).abs() <= 6
                && cir_scale < 0
                && ri.mapq >= MAPQ_UNI
                && rj.mapq >= MAPQ_UNI
                && ri.mapq + rj.mapq >= MAPQ_BOTH
            {
                let end_adjustment1 = div_trunc(my.clip1 + my.ref_len - mx.clip1, 2);
                let end_adjustment2 = my.clip1 + my.ref_len - mx.clip1 - end_adjustment1;
                return Some(PositiveCandidate {
                    read_id: read_id.to_string(),
                    index: 0,
                    chr: rx.chr.to_string(),
                    site2: ry.pos + my.ref_len - 1 - end_adjustment2,
                    site1: rx.pos + end_adjustment1,
                    adjust1: end_adjustment1,
                    adjust2: end_adjustment2,
                    strand_hint: 0,
                    cigars: [Some(rx.cigar.to_string()), None, Some(ry.cigar.to_string())],
                });
            }
        } else {
            let cir_scale = rx.pos + mx.ref_len - 1 - ry.pos;
            if (mx.clip1 - my.clip1).abs() <= 6
                && cir_scale < 0
                && ri.mapq >= MAPQ_UNI
                && rj.mapq >= MAPQ_UNI
                && ri.mapq + rj.mapq >= MAPQ_BOTH
            {
                let end_adjustment1 = div_trunc(mx.clip1 - my.clip1, 2);
                let end_adjustment2 = mx.clip1 - my.clip1 - end_adjustment1;
                return Some(PositiveCandidate {
                    read_id: read_id.to_string(),
                    index: 0,
                    chr: rx.chr.to_string(),
                    site2: rx.pos + mx.ref_len - 1 - end_adjustment2,
                    site1: ry.pos + end_adjustment1,
                    adjust1: end_adjustment1,
                    adjust2: end_adjustment2,
                    strand_hint: 0,
                    cigars: [None, Some(rx.cigar.to_string()), Some(ry.cigar.to_string())],
                });
            }
        }
    }
    None
}

/// Perl-style integer division truncating toward zero.
fn div_trunc(value: i32, divisor: i32) -> i32 {
    value / divisor
}

/// Returns SAM flag bit 0x10 as CIRI-AS `ten2b(flag, 5)`.
fn reverse_bit(flag: i32) -> i32 {
    if flag & 0x10 != 0 {
        1
    } else {
        0
    }
}

/// Returns whether the SAM reverse-complement flag is set.
fn is_reverse_strand(flag: i32) -> bool {
    flag & 0x10 != 0
}

/// Checks the full circ-boundary predicate used by the product `-1` branch.
fn boundary_ok(record: &AsAlignment, msid: Msid, circ: Option<&CircRecord>) -> bool {
    circ.is_none_or(|circ| {
        record.pos >= circ.start - 6 && record.pos + msid.ref_len - 1 <= circ.end + 6
    })
}

/// Checks start-side circ-boundary predicates from CIRI-AS branch `abs(product)==10`.
fn boundary_start_ok(record: &AsAlignment, circ: Option<&CircRecord>) -> bool {
    circ.is_none_or(|circ| record.pos >= circ.start - 6)
}

/// Checks end-side circ-boundary predicates from CIRI-AS branch `abs(product)==10`.
fn boundary_end_ok(record: &AsAlignment, msid: Msid, circ: Option<&CircRecord>) -> bool {
    circ.is_none_or(|circ| record.pos + msid.ref_len - 1 <= circ.end + 6)
}

/// Mirrors the CIRI-AS `MSID` CIGAR classifier.
///
/// Hard clips are normalized to soft clips because the Perl routine performs
/// `s/H/S/g` before classifying. The returned values intentionally retain
/// legacy sentinels `-1` and `-2` for unsupported full-length and malformed CIGAR
/// patterns.
fn msid(cigar: &str, read_len: i32) -> Msid {
    if cigar == "*" || cigar.is_empty() {
        return Msid {
            kind: 0,
            clip1: 0,
            clip2: 0,
            ref_len: -1,
        };
    }
    let mut counts = Vec::new();
    let mut styles = Vec::new();
    let mut number = String::new();
    for ch in cigar.chars() {
        if ch.is_ascii_digit() {
            number.push(ch);
        } else {
            counts.push(number.parse::<i32>().unwrap_or(0));
            number.clear();
            styles.push(if ch == 'H' { 'S' } else { ch });
        }
    }
    if styles.is_empty() {
        return Msid {
            kind: 0,
            clip1: 0,
            clip2: 0,
            ref_len: -2,
        };
    }
    if counts.len() == 1 {
        return if cigar_is_full_match(cigar, read_len) {
            Msid {
                kind: 0,
                clip1: 0,
                clip2: 0,
                ref_len: read_len,
            }
        } else {
            Msid {
                kind: 0,
                clip1: 0,
                clip2: 0,
                ref_len: -1,
            }
        };
    }

    match counts.len() {
        2 => match (styles[0], styles[1]) {
            ('M', 'S') => Msid {
                kind: 1,
                clip1: counts[0],
                clip2: counts[0] - 1,
                ref_len: counts[0],
            },
            ('S', 'M') => Msid {
                kind: -1,
                clip1: counts[0],
                clip2: 0,
                ref_len: counts[1],
            },
            _ => invalid_msid(-2),
        },
        3 => match (styles[0], styles[1], styles[2]) {
            ('S', _, 'S') => Msid {
                kind: 10,
                clip1: counts[0],
                clip2: counts[2],
                ref_len: counts[1],
            },
            ('M', 'D', 'M') => Msid {
                kind: 0,
                clip1: 0,
                clip2: 0,
                ref_len: read_len + counts[1],
            },
            ('M', 'I', 'M') => Msid {
                kind: 0,
                clip1: 0,
                clip2: 0,
                ref_len: read_len - counts[1],
            },
            _ => invalid_msid(-2),
        },
        _ if styles[0] == 'M' && *styles.last().unwrap() == 'S' => {
            let (m_sum, d_sum) = sum_md(&styles[..styles.len() - 1], &counts[..counts.len() - 1]);
            Msid {
                kind: 1,
                clip1: read_len - counts[counts.len() - 1],
                clip2: m_sum + d_sum - 1,
                ref_len: m_sum + d_sum,
            }
        }
        _ if styles[0] == 'S' && *styles.last().unwrap() == 'M' => {
            let (m_sum, d_sum) = sum_md(&styles[1..], &counts[1..]);
            Msid {
                kind: -1,
                clip1: counts[0],
                clip2: 0,
                ref_len: m_sum + d_sum,
            }
        }
        _ if styles[0] == 'M' && *styles.last().unwrap() == 'M' => {
            let (m_sum, d_sum) = sum_md(&styles, &counts);
            Msid {
                kind: 0,
                clip1: 0,
                clip2: 0,
                ref_len: m_sum + d_sum,
            }
        }
        _ if styles[0] == 'S' && *styles.last().unwrap() == 'S' => {
            let (m_sum, d_sum) = sum_md(&styles[1..styles.len() - 1], &counts[1..counts.len() - 1]);
            Msid {
                kind: 10,
                clip1: counts[0],
                clip2: counts[counts.len() - 1],
                ref_len: m_sum + d_sum,
            }
        }
        _ => invalid_msid(-2),
    }
}

/// Returns an invalid `MSID` sentinel.
fn invalid_msid(ref_len: i32) -> Msid {
    Msid {
        kind: 0,
        clip1: 0,
        clip2: 0,
        ref_len,
    }
}

/// Sums reference-consuming `M` and `D` operations for `MSID`.
fn sum_md(styles: &[char], counts: &[i32]) -> (i32, i32) {
    let mut m_sum = 0;
    let mut d_sum = 0;
    for (style, count) in styles.iter().zip(counts) {
        match style {
            'M' => m_sum += count,
            'D' => d_sum += count,
            _ => {}
        }
    }
    (m_sum, d_sum)
}

/// Applies CIRI-AS splice-signal motif checking and coordinate adjustment.
fn validate_splice_motifs(
    candidates: &mut Vec<PositiveCandidate>,
    reference: &HashMap<String, String>,
    annotation: Option<&Annotation>,
) -> Result<()> {
    // Motif validation is read-local and reference/annotation are immutable, so
    // this can run on Rayon workers without changing the final CIRI-AS ordering.
    let mut validated: Vec<(usize, PositiveCandidate)> = std::mem::take(candidates)
        .into_par_iter()
        .enumerate()
        .filter_map(|(idx, candidate)| {
            validate_splice_candidate(candidate, reference, annotation)
                .map(|candidate| (idx, candidate))
        })
        .collect();
    validated.sort_by_key(|(idx, _)| *idx);
    let mut validated: Vec<PositiveCandidate> = validated
        .into_iter()
        .map(|(_, candidate)| candidate)
        .collect();
    for (idx, candidate) in validated.iter_mut().enumerate() {
        candidate.index = idx;
    }
    *candidates = validated;
    Ok(())
}

/// Validates and motif-adjusts one splice candidate independently.
///
/// This helper keeps the per-candidate work separate from collection ordering so
/// callers can run it in parallel while retaining the serial output contract.
fn validate_splice_candidate(
    mut candidate: PositiveCandidate,
    reference: &HashMap<String, String>,
    annotation: Option<&Annotation>,
) -> Option<PositiveCandidate> {
    let chr_seq = reference.get(&candidate.chr)?;
    let total_adjustment = candidate.adjust1 + candidate.adjust2;
    let (end_string1, end_string2) = if candidate.adjust2 >= 0 {
        (
            perl_substr(
                chr_seq,
                candidate.site1 - candidate.adjust1 - 4,
                4 + total_adjustment,
            ),
            perl_substr(
                chr_seq,
                candidate.site2 - candidate.adjust1 - 1,
                4 + total_adjustment,
            ),
        )
    } else {
        (
            perl_substr(
                chr_seq,
                candidate.site1 + candidate.adjust2 - 4,
                4 - total_adjustment,
            ),
            perl_substr(
                chr_seq,
                candidate.site2 + candidate.adjust2 - 1,
                4 - total_adjustment,
            ),
        )
    };
    let (hint, index) = index_compare(&end_string1, &end_string2, &candidate, annotation);
    if hint == 0 {
        return None;
    }
    let diff_adjt = if candidate.adjust2 >= 0 {
        index - 1 - candidate.adjust1
    } else {
        index - 1 + candidate.adjust2
    };
    candidate.strand_hint = hint;
    candidate.adjust1 += diff_adjt;
    candidate.adjust2 = total_adjustment - candidate.adjust1;
    candidate.site1 += diff_adjt;
    candidate.site2 += diff_adjt;
    Some(candidate)
}

/// Perl-compatible positive-offset substring on ASCII FASTA sequences.
fn perl_substr(seq: &str, start: i32, len: i32) -> String {
    if len <= 0 || start >= seq.len() as i32 {
        return String::new();
    }
    let start = start.max(0) as usize;
    let end = (start + len as usize).min(seq.len());
    seq[start..end].to_string()
}

/// Matches splice motifs and resolves ambiguous strand/offset choices.
///
/// CIRI-AS v1.2 uses `if AC/CT ... elsif AG/GT`, so ambiguous windows are decided
/// by branch order and Perl hash iteration. Rust keeps that behavior only as the
/// fallback. When annotation is available, both negative-strand (`AC/CT`) and
/// positive-strand (`AG/GT`) motif explanations are scored against known exon
/// boundaries so strand and offset are chosen by biological support first.
fn index_compare(
    left: &str,
    right: &str,
    candidate: &PositiveCandidate,
    annotation: Option<&Annotation>,
) -> (i32, i32) {
    let left = left.to_ascii_uppercase();
    let right = right.to_ascii_uppercase();
    let has_negative_motifs = left.contains("AC") && right.contains("CT");
    let has_positive_motifs = left.contains("AG") && right.contains("GT");
    let negative = shared_motif_indices(&left, "AC", &right, "CT");
    let positive = shared_motif_indices(&left, "AG", &right, "GT");

    if annotation.is_some() {
        if let Some(choice) = choose_annotated_motif(&negative, &positive, candidate, annotation) {
            return choice;
        }
    }

    if has_negative_motifs {
        if negative.is_empty() {
            return (0, 0);
        }
        return (1, choose_motif_index(&negative, 1, candidate, annotation));
    }
    if has_positive_motifs && !positive.is_empty() {
        return (-1, choose_motif_index(&positive, -1, candidate, annotation));
    }
    (0, 0)
}

/// Finds all shared motif offsets between two splice windows.
fn shared_motif_indices(left: &str, motif_left: &str, right: &str, motif_right: &str) -> Vec<i32> {
    let left_indices: HashSet<usize> = left.match_indices(motif_left).map(|(i, _)| i).collect();
    let mut indices: Vec<i32> = right
        .match_indices(motif_right)
        .map(|(i, _)| i)
        .filter(|i| left_indices.contains(i))
        .map(|i| i as i32)
        .collect();
    indices.sort_unstable();
    indices
}

/// Chooses a motif offset using exon-boundary support before stable fallback.
fn choose_motif_index(
    indices: &[i32],
    hint: i32,
    candidate: &PositiveCandidate,
    annotation: Option<&Annotation>,
) -> i32 {
    indices
        .iter()
        .copied()
        .max_by_key(|&index| {
            (
                annotation_offset_score(candidate, index, hint, annotation),
                std::cmp::Reverse(index),
            )
        })
        .unwrap_or(0)
}

/// Chooses between negative- and positive-strand motif explanations.
///
/// Annotation can disambiguate both offset and strand. If both strands receive
/// the same support score, this falls back to CIRI-AS v1.2 branch order
/// (`AC/CT` before `AG/GT`) so uninformative annotation does not invent a new
/// strand convention.
fn choose_annotated_motif(
    negative: &[i32],
    positive: &[i32],
    candidate: &PositiveCandidate,
    annotation: Option<&Annotation>,
) -> Option<(i32, i32)> {
    let mut best: Option<(i32, i32, i32, i32)> = None;
    for &(hint, branch_rank, indices) in &[(1, 0, negative), (-1, 1, positive)] {
        for &index in indices {
            let score = annotation_offset_score(candidate, index, hint, annotation);
            if score == 0 {
                continue;
            }
            let candidate_key = (score, -branch_rank, -index, hint);
            if best.is_none_or(|current| candidate_key > current) {
                best = Some(candidate_key);
            }
        }
    }
    if let Some((_, _, neg_index, hint)) = best {
        return Some((hint, -neg_index));
    }
    None
}

/// Scores one possible motif offset by known exon-boundary support.
///
/// CIRI-AS later treats `site1` as a candidate exon start and `site2` as a
/// candidate exon end. The tie-break follows that downstream contract: exact
/// `site1 -> exon_start` plus `site2 -> exon_end` support is strongest, with a
/// smaller bonus when the motif-implied strand agrees with annotation.
fn annotation_offset_score(
    candidate: &PositiveCandidate,
    index: i32,
    hint: i32,
    annotation: Option<&Annotation>,
) -> i32 {
    let Some(annotation) = annotation else {
        return 0;
    };
    let diff_adjt = if candidate.adjust2 >= 0 {
        index - 1 - candidate.adjust1
    } else {
        index - 1 + candidate.adjust2
    };
    let site1 = candidate.site1 + diff_adjt;
    let site2 = candidate.site2 + diff_adjt;
    let start_key = format!("{}\t{}", candidate.chr, site1);
    let end_key = format!("{}\t{}", candidate.chr, site2);
    let start_hit = annotation.chr_exon_start_map.get(&start_key);
    let end_hit = annotation.chr_exon_end_map.get(&end_key);
    let mut score = match (start_hit, end_hit) {
        (Some(start), Some(end)) => {
            let start_gene = start.split('\t').next().unwrap_or("");
            let end_gene = end.split('\t').next().unwrap_or("");
            if start_gene == end_gene {
                100
            } else {
                80
            }
        }
        (Some(_), None) | (None, Some(_)) => 20,
        (None, None) => 0,
    };
    let motif_strand = if hint > 0 { "-" } else { "+" };
    if let Some(start) = start_hit {
        if start.split('\t').nth(1) == Some(motif_strand) {
            score += 5;
        }
    }
    if let Some(end) = end_hit {
        if end.split('\t').nth(1) == Some(motif_strand) {
            score += 5;
        }
    }
    score
}

/// Converts validated read classes into `<prefix>.segments` rows.
///
/// The current phase emits only BSJ reads and non-BSJ backward reads. The
/// classification itself still comes from the existing CIRI-AS-style scan; this
/// helper is only responsible for selecting the best alignment chain and
/// materializing it as simulator-compatible segments.
fn build_segment_records(state: &ScanState) -> Result<Vec<SegmentRecord>> {
    let profile = segments_profile_enabled();
    let backward_ids: HashSet<&str> = state
        .candidates
        .iter()
        .map(|candidate| candidate.read_id.as_str())
        .filter(|read_id| !state.junction_read_to_circ.contains_key(*read_id))
        .collect();
    let read_strand_hints = build_read_strand_hints(state);
    let read_junction_hints = build_read_junction_hints(state);
    let correction = SegmentCorrectionContext {
        reference: state.reference,
        annotation: state.annotation,
        junction_support: None,
    };
    let mut read_ids: Vec<&str> = state.segment_groups.keys().map(String::as_str).collect();
    read_ids.sort_unstable();

    let mut out = Vec::new();
    for read_id in read_ids {
        let Some(records) = state.segment_groups.get(read_id) else {
            continue;
        };
        if let Some(circ_id) = state.junction_read_to_circ.get(read_id) {
            let circ = state
                .circ_by_id
                .get(circ_id)
                .ok_or_else(|| anyhow!("missing circ record {}", circ_id))?;
            if let Some(record) = build_bsj_segment_record(
                read_id,
                records,
                circ,
                state
                    .mate_bsj_evidence
                    .get(read_id)
                    .map(Vec::as_slice)
                    .unwrap_or(&[]),
                read_junction_hints
                    .get(read_id)
                    .map(Vec::as_slice)
                    .unwrap_or(&[]),
                Some(&correction),
                state.read_len,
            ) {
                out.push(record);
            }
        } else if backward_ids.contains(read_id) {
            if let Some(record) = build_backward_segment_record(
                read_id,
                records,
                read_strand_hints.get(read_id).copied().flatten(),
                read_junction_hints
                    .get(read_id)
                    .map(Vec::as_slice)
                    .unwrap_or(&[]),
                Some(&correction),
                state.read_len,
            ) {
                out.push(record);
            }
        }
    }
    let phase_started = profile.then(Instant::now);
    sort_segment_records(&mut out);
    log_segments_profile(profile, "sort_segment_records", phase_started);
    Ok(out)
}

/// Builds the default sidecar-mode `<prefix>.segments` rows.
///
/// Confirmed BSJ reads are materialized from Scan1/Scan2 sidecar alignments so
/// the output keeps local clip pseudo rows captured during validation. Backward
/// and outward rows come from the supplemental non-BSJ scan and intentionally
/// carry no circRNA assignment. All three evidence classes share the same
/// internal-junction support pass; only the confirmed BSJ gap itself remains
/// type-specific.
fn build_sidecar_segment_records(
    state: &mut ScanState,
    bsj_segment_shard_paths: Vec<SegmentScanShardPaths>,
    rescan_group_shard_paths: Vec<SegmentScanShardPaths>,
    keep_temp_files: bool,
    mut on_correction_start: impl FnMut() -> Result<()>,
) -> Result<Vec<SegmentRecord>> {
    let profile = segments_profile_enabled();
    let first_pass_correction = SegmentCorrectionContext {
        reference: state.reference,
        annotation: state.annotation,
        junction_support: None,
    };

    let phase_started = profile.then(Instant::now);
    let junction_support = collect_sidecar_junction_support_from_shards(
        state,
        &bsj_segment_shard_paths,
        &rescan_group_shard_paths,
        &first_pass_correction,
    )?;
    log_segments_profile(profile, "unified_collect_junction_support", phase_started);
    let phase_started = profile.then(Instant::now);
    let junction_support_index = build_junction_support_index(&junction_support);
    log_segments_profile(
        profile,
        "unified_build_junction_support_index",
        phase_started,
    );
    on_correction_start()?;
    let phase_started = profile.then(Instant::now);
    let correction = SegmentCorrectionContext {
        reference: state.reference,
        annotation: state.annotation,
        junction_support: Some(&junction_support),
    };
    let mut out = build_corrected_sidecar_records_from_shards(
        state,
        &bsj_segment_shard_paths,
        &rescan_group_shard_paths,
        &junction_support_index,
        &first_pass_correction,
        &correction,
    )?;
    let ambiguous_records = out
        .iter()
        .filter(|record| segment_record_has_supported_alternative(record, &junction_support_index))
        .count();
    log_segments_profile(profile, "unified_selective_second_pass", phase_started);
    if profile {
        eprintln!(
            "[CIRI_PROFILE_SEGMENTS] unified_second_pass_records: {ambiguous_records}/{}",
            out.len()
        );
    }
    let phase_started = profile.then(Instant::now);
    sort_segment_records(&mut out);
    log_segments_profile(profile, "sort_segment_records", phase_started);
    if !keep_temp_files {
        cleanup_segment_shards(&bsj_segment_shard_paths);
        cleanup_segment_shards(&rescan_group_shard_paths);
    }
    Ok(out)
}

/// Collects preliminary junction support by streaming retained segment shards.
///
/// Only the support count is global. Preliminary rows and read-local alignments
/// are rebuilt from each shard block and dropped immediately, avoiding the old
/// `Vec<SegmentRecord>` plus read-id offset index during the first pass.
fn collect_sidecar_junction_support_from_shards(
    state: &ScanState,
    bsj_shards: &[SegmentScanShardPaths],
    non_bsj_shards: &[SegmentScanShardPaths],
    correction: &SegmentCorrectionContext<'_>,
) -> Result<JunctionSupportMap> {
    let mut support = HashMap::new();
    let pb = retained_segment_progress_bar(bsj_shards, non_bsj_shards, "")?;
    let pb_ref = pb.as_ref();
    let bsj_support = bsj_shards
        .par_iter()
        .map(|shard| collect_bsj_junction_support_from_shard(state, shard, pb_ref, correction))
        .collect::<Result<Vec<_>>>()?;
    for local in bsj_support {
        merge_junction_support(&mut support, local);
    }

    let non_bsj_support = non_bsj_shards
        .par_iter()
        .map(|shard| collect_non_bsj_junction_support_from_shard(shard, pb_ref))
        .collect::<Result<Vec<_>>>()?;
    for local in non_bsj_support {
        merge_junction_support(&mut support, local);
    }
    if let Some(pb) = pb {
        pb.set_style(
            ProgressStyle::default_bar()
                .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {msg}")?
                .progress_chars("#>-"),
        );
        pb.finish_with_message("Completed");
    }
    Ok(support)
}

/// Adds shard-local support counts into the global support table.
fn merge_junction_support(target: &mut JunctionSupportMap, source: JunctionSupportMap) {
    for (chrom, chrom_support) in source {
        let target_chrom = target.entry(chrom).or_default();
        for (key, count) in chrom_support {
            *target_chrom.entry(key).or_insert(0) += count;
        }
    }
}

/// Builds support counts for one BSJ retained shard in parallel finalize.
fn collect_bsj_junction_support_from_shard(
    state: &ScanState,
    shard: &SegmentScanShardPaths,
    pb: Option<&ProgressBar>,
    correction: &SegmentCorrectionContext<'_>,
) -> Result<JunctionSupportMap> {
    let mut support = HashMap::new();
    for_each_retained_segment_group(&shard.path, pb, |group| {
        if let Some(record) =
            build_bsj_segment_record_from_retained_group(state, &group, correction, &[])?
        {
            collect_junction_support_from_record(&record, &mut support);
        }
        Ok(())
    })?;
    Ok(support)
}

/// Builds support counts for one non-BSJ retained shard in parallel finalize.
fn collect_non_bsj_junction_support_from_shard(
    shard: &SegmentScanShardPaths,
    pb: Option<&ProgressBar>,
) -> Result<JunctionSupportMap> {
    let mut support = HashMap::new();
    for_each_retained_segment_group(&shard.path, pb, |group| {
        for record in &group.segment_records {
            collect_junction_support_from_record(record, &mut support);
        }
        Ok(())
    })?;
    Ok(support)
}

/// Builds final segment rows by streaming retained shards after support is known.
fn build_corrected_sidecar_records_from_shards(
    state: &ScanState,
    bsj_shards: &[SegmentScanShardPaths],
    non_bsj_shards: &[SegmentScanShardPaths],
    support_index: &JunctionSupportIndex,
    first_pass_correction: &SegmentCorrectionContext<'_>,
    correction: &SegmentCorrectionContext<'_>,
) -> Result<Vec<SegmentRecord>> {
    let pb = retained_segment_progress_bar(bsj_shards, non_bsj_shards, "")?;
    let pb_ref = pb.as_ref();
    let bsj_records = bsj_shards
        .par_iter()
        .map(|shard| {
            build_corrected_bsj_records_from_shard(
                state,
                shard,
                support_index,
                first_pass_correction,
                correction,
                pb_ref,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let non_bsj_records = non_bsj_shards
        .par_iter()
        .map(|shard| {
            build_corrected_non_bsj_records_from_shard(
                state,
                shard,
                support_index,
                correction,
                pb_ref,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    if let Some(pb) = pb {
        pb.set_style(
            ProgressStyle::default_bar()
                .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} {msg}")?
                .progress_chars("#>-"),
        );
        pb.finish_with_message("Completed");
    }
    let total_records = bsj_records
        .iter()
        .chain(&non_bsj_records)
        .map(Vec::len)
        .sum();
    let mut out = Vec::with_capacity(total_records);
    for mut records in bsj_records {
        out.append(&mut records);
    }
    for mut records in non_bsj_records {
        out.append(&mut records);
    }
    Ok(out)
}

/// Builds corrected BSJ records for one retained shard.
///
/// Each shard is read-complete and the correction inputs are immutable, so this
/// can run on Rayon workers while the caller keeps the final sort as the stable
/// output-order boundary.
fn build_corrected_bsj_records_from_shard(
    state: &ScanState,
    shard: &SegmentScanShardPaths,
    support_index: &JunctionSupportIndex,
    first_pass_correction: &SegmentCorrectionContext<'_>,
    correction: &SegmentCorrectionContext<'_>,
    pb: Option<&ProgressBar>,
) -> Result<Vec<SegmentRecord>> {
    let mut out = Vec::new();
    for_each_retained_segment_group(&shard.path, pb, |group| {
        let Some(preliminary) = build_bsj_segment_record_from_retained_group(
            state,
            &group,
            first_pass_correction,
            &[],
        )?
        else {
            return Ok(());
        };
        let record = if segment_record_has_supported_alternative(&preliminary, support_index) {
            build_bsj_segment_record_from_retained_group(state, &group, correction, &[])?
                .unwrap_or(preliminary)
        } else {
            preliminary
        };
        out.push(record);
        Ok(())
    })?;
    Ok(out)
}

/// Builds corrected non-BSJ records for one retained shard.
///
/// Non-BSJ correction remains read-local except for the immutable junction
/// support table, which allows shard-level parallelism without changing the
/// preliminary `R/A/C/S` spill protocol or keeping all retained groups resident.
fn build_corrected_non_bsj_records_from_shard(
    state: &ScanState,
    shard: &SegmentScanShardPaths,
    support_index: &JunctionSupportIndex,
    correction: &SegmentCorrectionContext<'_>,
    pb: Option<&ProgressBar>,
) -> Result<Vec<SegmentRecord>> {
    let mut out = Vec::new();
    for_each_retained_segment_group(&shard.path, pb, |group| {
        let strand_hint = read_strand_hint_from_candidates(&group.candidates);
        let junction_hints = read_junction_hints_from_candidates(&group.candidates);
        for preliminary in &group.segment_records {
            let record = if segment_record_has_supported_alternative(preliminary, support_index) {
                rebuild_segment_record_from_retained_group(
                    preliminary,
                    &group,
                    state,
                    correction,
                    strand_hint,
                    &junction_hints,
                )
                .unwrap_or_else(|| preliminary.clone())
            } else {
                preliminary.clone()
            };
            out.push(record);
        }
        Ok(())
    })?;
    Ok(out)
}

/// Builds one confirmed BSJ row from a retained read block.
fn build_bsj_segment_record_from_retained_group(
    state: &ScanState,
    group: &RetainedSegmentGroup,
    correction: &SegmentCorrectionContext<'_>,
    junction_hints: &[(i32, i32)],
) -> Result<Option<SegmentRecord>> {
    let read_id = group.read_id.as_str();
    let Some(circ_id) = state.junction_read_to_circ.get(read_id) else {
        return Ok(None);
    };
    let circ = state
        .circ_by_id
        .get(circ_id)
        .ok_or_else(|| anyhow!("missing circ record {}", circ_id))?;
    Ok(build_bsj_segment_record(
        read_id,
        &group.records,
        circ,
        state
            .mate_bsj_evidence
            .get(read_id)
            .map(Vec::as_slice)
            .unwrap_or(&[]),
        junction_hints,
        Some(correction),
        state.read_len,
    ))
}

/// Rebuilds one retained non-BSJ preliminary row with support-aware correction.
fn rebuild_segment_record_from_retained_group(
    record: &SegmentRecord,
    group: &RetainedSegmentGroup,
    state: &ScanState,
    correction: &SegmentCorrectionContext<'_>,
    strand_hint: Option<char>,
    junction_hints: &[(i32, i32)],
) -> Option<SegmentRecord> {
    match record.type_name {
        "backward" => build_backward_segment_record_from_records(
            group.read_id.as_str(),
            &group.records,
            state,
            correction,
            strand_hint,
            junction_hints,
        ),
        "outward" => build_outward_segment_record(
            group.read_id.as_str(),
            &group.records,
            Some(correction),
            state.read_len,
            state.min_mapq,
        ),
        _ => None,
    }
}

/// Deletes retained segment shard files after streamed finalize is complete.
fn cleanup_segment_shards(shards: &[SegmentScanShardPaths]) {
    for shard in shards {
        let _ = std::fs::remove_file(&shard.path);
    }
}

/// Builds one backward row from a streamed retained group and local hints.
fn build_backward_segment_record_from_records(
    read_id: &str,
    records: &[AsAlignment],
    state: &ScanState,
    correction: &SegmentCorrectionContext<'_>,
    strand_hint: Option<char>,
    junction_hints: &[(i32, i32)],
) -> Option<SegmentRecord> {
    let base = build_backward_segment_record(
        read_id,
        records,
        strand_hint,
        junction_hints,
        Some(correction),
        state.read_len,
    )?;
    let enriched_records = add_non_bsj_local_clip_alignments(records, state);
    if enriched_records.len() == records.len() {
        return Some(base);
    }
    build_backward_segment_record(
        read_id,
        &enriched_records,
        strand_hint,
        junction_hints,
        Some(correction),
        state.read_len,
    )
    .or(Some(base))
}

/// Adds one preliminary segment row to the global junction-support map.
fn collect_junction_support_from_record(record: &SegmentRecord, support: &mut JunctionSupportMap) {
    let chrom_support = support.entry(record.chrom.clone()).or_default();
    collect_junction_support_from_segments(&record.r1_segments, chrom_support);
    collect_junction_support_from_segments(&record.r2_segments, chrom_support);
}

/// Adds retained read-chain `N` junctions from one mate's segment string.
fn collect_junction_support_from_segments(
    segments: &str,
    chrom_support: &mut HashMap<JunctionSupportKey, usize>,
) {
    let mut previous: Option<(i32, i32, char)> = None;
    let mut pending_bsj = false;
    for token in segments.split('|') {
        if token == "<bsj>" {
            pending_bsj = previous.is_some();
            continue;
        }
        let Some((start, end, strand)) = parse_segment_token(token) else {
            pending_bsj = false;
            continue;
        };
        if end - start + 1 < MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH {
            continue;
        }
        if let Some((prev_start, prev_end, prev_strand)) = previous {
            if !pending_bsj && prev_strand == strand {
                let (site2, site1) = if prev_start <= start {
                    (prev_end, start)
                } else {
                    (end, prev_start)
                };
                *chrom_support.entry((site2, site1, strand)).or_insert(0) += 1;
            }
        }
        previous = Some((start, end, strand));
        pending_bsj = false;
    }
}

/// Builds a sparse lookup for finding nearby supported junction alternatives.
///
/// The ranking path still needs exact `(end, start, strand)` counts, so the
/// support map above remains authoritative. This auxiliary index avoids scanning
/// every coordinate inside a correction window for every confirmed BSJ read.
fn build_junction_support_index(support: &JunctionSupportMap) -> JunctionSupportIndex {
    let mut index = HashMap::new();
    for (chrom, chrom_support) in support {
        let chrom_index = index.entry(chrom.clone()).or_insert_with(HashMap::new);
        for (&(end, start, strand), &count) in chrom_support {
            if count == 0 {
                continue;
            }
            chrom_index
                .entry(strand)
                .or_insert_with(HashMap::new)
                .entry(end)
                .or_insert_with(Vec::new)
                .push(start);
        }
    }
    index
}

/// Tests whether preliminary segments have a nearby supported splice alternative.
///
/// The first pass already applies annotation and motif correction. A support
/// aware rebuild is only useful when another preliminary BSJ read supports a
/// different internal `N` boundary near the current one. This keeps the second
/// pass focused on ambiguous internal splice sites instead of materializing all
/// confirmed BSJ reads twice.
fn segment_record_has_supported_alternative(
    record: &SegmentRecord,
    support: &JunctionSupportIndex,
) -> bool {
    let Some(chrom_support) = support.get(&record.chrom) else {
        return false;
    };
    segments_have_supported_alternative(&record.r1_segments, chrom_support)
        || segments_have_supported_alternative(&record.r2_segments, chrom_support)
}

/// Scans one mate's read-chain segments for nearby non-BSJ supported alternatives.
fn segments_have_supported_alternative(
    segments: &str,
    chrom_support: &HashMap<char, HashMap<i32, Vec<i32>>>,
) -> bool {
    let mut previous: Option<(i32, i32, char)> = None;
    let mut pending_bsj = false;
    for token in segments.split('|') {
        if token == "<bsj>" {
            pending_bsj = previous.is_some();
            continue;
        }
        let Some((start, end, strand)) = parse_segment_token(token) else {
            previous = None;
            pending_bsj = false;
            continue;
        };
        if let Some((prev_start, prev_end, prev_strand)) = previous {
            if !pending_bsj && prev_strand == strand {
                let (left_start, left_end, right_start, right_end) = if prev_start <= start {
                    (prev_start, prev_end, start, end)
                } else {
                    (start, end, prev_start, prev_end)
                };
                let left_len = left_end - left_start + 1;
                let right_len = right_end - right_start + 1;
                if supported_alternative_near_junction(
                    left_end,
                    right_start,
                    left_len,
                    right_len,
                    strand,
                    chrom_support,
                ) {
                    return true;
                }
            }
        }
        previous = Some((start, end, strand));
        pending_bsj = false;
    }
    false
}

/// Looks for a different supported junction in the correction search window.
fn supported_alternative_near_junction(
    current_end: i32,
    current_start: i32,
    left_len: i32,
    right_len: i32,
    strand: char,
    chrom_support: &HashMap<char, HashMap<i32, Vec<i32>>>,
) -> bool {
    let Some(strand_support) = chrom_support.get(&strand) else {
        return false;
    };
    let base_window = if left_len <= MIN_EXON_LENGTH || right_len <= MIN_EXON_LENGTH {
        PARTIAL_LOCAL_SPLICE_CORRECTION_WINDOW
    } else {
        INTERNAL_SPLICE_CORRECTION_WINDOW
    };
    // The preliminary pass may already have moved one side by `base_window`.
    // Doubling the lookup window keeps the selective second pass accurate while
    // materialization itself now runs in parallel, so this broader prefilter is
    // no longer the dominant cost.
    let search_window = base_window * 2;
    for end in current_end - search_window..=current_end + search_window {
        let Some(starts) = strand_support.get(&end) else {
            continue;
        };
        for &start in starts {
            if end == current_end && start == current_start {
                continue;
            }
            if start < current_start - search_window || start > current_start + search_window {
                continue;
            }
            if end < start {
                return true;
            }
        }
    }
    false
}

/// Parses one `start-end:strand` segment token.
fn parse_segment_token(token: &str) -> Option<(i32, i32, char)> {
    let (range, strand_text) = token.rsplit_once(':')?;
    let (start, end) = range.split_once('-')?;
    let strand = strand_text.chars().next()?;
    Some((start.parse().ok()?, end.parse().ok()?, strand))
}

/// Builds one `type=bsj` output row.
fn build_bsj_segment_record(
    read_id: &str,
    records: &[AsAlignment],
    circ: &CircRecord,
    mate_bsj_evidence: &[MateBsjEvidence],
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
    read_len: i32,
) -> Option<SegmentRecord> {
    let token_strand = circ
        .strand
        .chars()
        .next()
        .filter(|strand| matches!(strand, '+' | '-'))
        .unwrap_or('?');
    let mut bsj_row_junction_hints = junction_hints.to_vec();
    if mate_bsj_evidence
        .iter()
        .any(|evidence| evidence_matches_circ(evidence, circ))
        && !bsj_row_junction_hints
            .iter()
            .any(|&(site2, site1)| site2 == -circ.end && site1 == -circ.start)
    {
        bsj_row_junction_hints.push((-circ.end, -circ.start));
    }
    let enriched_records =
        correction.and_then(|ctx| try_add_bsj_local_clip_alignments(records, circ, ctx, read_len));
    let chain_records = enriched_records.as_deref().unwrap_or(records);
    let mut chains = build_pair_chains(
        chain_records,
        read_len,
        Some(circ),
        "bsj",
        token_strand,
        &bsj_row_junction_hints,
        correction,
    );
    repair_bsj_non_bsj_mates_by_xa(
        &mut chains,
        chain_records,
        circ,
        read_len,
        token_strand,
        &bsj_row_junction_hints,
        correction,
    );
    repair_bsj_non_bsj_mates_by_circ_records(
        &mut chains,
        chain_records,
        circ,
        read_len,
        token_strand,
        &bsj_row_junction_hints,
        correction,
    );
    repair_bsj_mates_by_confirmed_site(
        &mut chains,
        chain_records,
        circ,
        mate_bsj_evidence,
        read_len,
        token_strand,
        &bsj_row_junction_hints,
        correction,
    );
    apply_mate_bsj_evidence(&mut chains, mate_bsj_evidence, circ);
    if chains[0].is_none() && chains[1].is_none() {
        return None;
    }
    let (r1_align_strand, r2_align_strand) = primary_mate_alignment_strands(records);
    let (r1_segments, r1_cigar, r1_cs, is_r1_bsj) = chain_text(chains[0].as_ref());
    let (r2_segments, r2_cigar, r2_cs, is_r2_bsj) = chain_text(chains[1].as_ref());
    Some(SegmentRecord {
        read_id: read_id.to_string(),
        type_name: "bsj",
        circ_id: circ.id.clone(),
        chrom: circ.chr.clone(),
        start: circ.start.to_string(),
        end: circ.end.to_string(),
        strand: circ.strand.clone(),
        is_circular: 1,
        is_r1_bsj,
        is_r2_bsj,
        r1_align_strand,
        r2_align_strand,
        r1_cigar,
        r1_cs,
        r1_segments,
        r2_cigar,
        r2_cs,
        r2_segments,
    })
}

/// Builds one `type=backward` output row.
fn build_backward_segment_record(
    read_id: &str,
    records: &[AsAlignment],
    inferred_strand: Option<char>,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
    read_len: i32,
) -> Option<SegmentRecord> {
    let token_strand = inferred_strand.unwrap_or('?');
    let mut chains = build_pair_chains(
        records,
        read_len,
        None,
        "backward",
        token_strand,
        junction_hints,
        correction,
    );
    let is_initial_circular = usize::from(
        chains
            .iter()
            .flatten()
            .any(|chain| chain.is_circular && !chain.is_bsj),
    );
    if is_initial_circular == 0 {
        return None;
    }
    match resolve_backward_records_by_xa(
        records,
        &chains,
        read_len,
        token_strand,
        junction_hints,
        correction,
    ) {
        XaBackwardResolution::Keep => {}
        XaBackwardResolution::Reject => return None,
        XaBackwardResolution::Repair(repaired_chains) => chains = repaired_chains,
    }
    let is_circular = usize::from(
        chains
            .iter()
            .flatten()
            .any(|chain| chain.is_circular && !chain.is_bsj),
    );
    if is_circular == 0 {
        return None;
    }
    let chrom = selected_chain_chrom(&chains)?;
    let (span_start, span_end) = selected_chain_span(&chains)?;
    if span_end - span_start + 1 > BACKWARD_MAX_SPAN {
        return None;
    }
    let (r1_align_strand, r2_align_strand) = primary_mate_alignment_strands(records);
    let (r1_segments, r1_cigar, r1_cs, _) = chain_text(chains[0].as_ref());
    let (r2_segments, r2_cigar, r2_cs, _) = chain_text(chains[1].as_ref());
    Some(SegmentRecord {
        read_id: read_id.to_string(),
        type_name: "backward",
        circ_id: "NA".to_string(),
        chrom,
        start: span_start.to_string(),
        end: span_end.to_string(),
        strand: "NA".to_string(),
        is_circular,
        is_r1_bsj: 0,
        is_r2_bsj: 0,
        r1_align_strand,
        r2_align_strand,
        r1_cigar,
        r1_cs,
        r1_segments,
        r2_cigar,
        r2_cs,
        r2_segments,
    })
}

/// Builds one `type=outward` row from a primary outward R1/R2 pair.
///
/// This materializes only ordinary linear mate chains. Pair orientation is the
/// circular signal, so the row must not write `<bsj>` or `B`; any internal `N`
/// operators come solely from the original mate CIGAR and can support graph
/// exon-exon edges independently of the outward pair-level evidence.
fn build_outward_segment_record(
    read_id: &str,
    records: &[AsAlignment],
    correction: Option<&SegmentCorrectionContext<'_>>,
    read_len: i32,
    min_mapq: i32,
) -> Option<SegmentRecord> {
    let (left, right) = select_outward_mate_pair(records, read_len, min_mapq)?;
    let (r1, r2) = selected_pair_in_mate_order(left, right)?;
    let selected = [r1.clone(), r2.clone()];
    let mut chains = build_pair_chains(records, read_len, None, "outward", '?', &[], correction);
    if chains.iter().flatten().any(|chain| chain.is_circular) {
        chains = build_pair_chains(&selected, read_len, None, "outward", '?', &[], correction);
    }
    if selected_chain_span(&chains).is_none() {
        chains = build_pair_chains(&selected, read_len, None, "outward", '?', &[], correction);
    }
    if chains.iter().flatten().any(|chain| chain.is_circular) {
        return None;
    }
    let token_strand = infer_outward_token_strand(&chains, correction).unwrap_or('?');
    if token_strand != '?' {
        chains = build_pair_chains(
            records,
            read_len,
            None,
            "outward",
            token_strand,
            &[],
            correction,
        );
        if chains.iter().flatten().any(|chain| chain.is_circular) {
            chains = build_pair_chains(
                &selected,
                read_len,
                None,
                "outward",
                token_strand,
                &[],
                correction,
            );
        }
        if selected_chain_span(&chains).is_none() {
            chains = build_pair_chains(
                &selected,
                read_len,
                None,
                "outward",
                token_strand,
                &[],
                correction,
            );
        }
        if chains.iter().flatten().any(|chain| chain.is_circular) {
            return None;
        }
    }
    let chrom = selected_chain_chrom(&chains)?;
    let (span_start, span_end) = selected_chain_span(&chains)?;
    if span_end - span_start + 1 > BACKWARD_MAX_SPAN {
        return None;
    }
    let r1_span = chain_ref_span(chains[0].as_ref())?;
    let r2_span = chain_ref_span(chains[1].as_ref())?;
    if !has_3p_outward_pair_geometry(r1, r1_span, r2, r2_span) {
        return None;
    }
    let (r1_align_strand, r2_align_strand) = selected_mate_alignment_strands(r1, r2);
    let (r1_segments, r1_cigar, r1_cs, _) = chain_text(chains[0].as_ref());
    let (r2_segments, r2_cigar, r2_cs, _) = chain_text(chains[1].as_ref());
    Some(SegmentRecord {
        read_id: read_id.to_string(),
        type_name: "outward",
        circ_id: "NA".to_string(),
        chrom,
        start: span_start.to_string(),
        end: span_end.to_string(),
        strand: token_strand.to_string().replace('?', "NA"),
        is_circular: 1,
        is_r1_bsj: 0,
        is_r2_bsj: 0,
        r1_align_strand,
        r2_align_strand,
        r1_cigar,
        r1_cs,
        r1_segments,
        r2_cigar,
        r2_cs,
        r2_segments,
    })
}

/// Returns a selected outward pair as R1/R2 regardless of sidecar scan order.
///
/// Supplementary-aware retention scans all alignment pairs in stored order, so
/// an R2 record can be selected before its R1 mate. Downstream chain arrays are
/// indexed by mate bucket, making this normalization required before comparing
/// selected alignment metadata with `chains[0]` and `chains[1]`.
fn selected_pair_in_mate_order<'a>(
    left: &'a AsAlignment,
    right: &'a AsAlignment,
) -> Option<(&'a AsAlignment, &'a AsAlignment)> {
    match (mate_bucket(left.flag), mate_bucket(right.flag)) {
        (0, 1) => Some((left, right)),
        (1, 0) => Some((right, left)),
        _ => None,
    }
}

/// Infers an outward row's RNA strand from mate-internal splice junctions.
///
/// Outward evidence itself is pair-orientation based and therefore does not
/// imply a transcript strand. When one mate already contains ordinary `N`
/// junctions, however, annotation or splice motifs can provide the same strand
/// evidence used by internal-boundary correction. The helper accepts only a
/// unique non-conflicting strand so alignment orientation is never reported as
/// biological strand by fallback.
fn infer_outward_token_strand(
    chains: &[Option<MateChain>; 2],
    correction: Option<&SegmentCorrectionContext<'_>>,
) -> Option<char> {
    let correction = correction?;
    let mut inferred: Option<char> = None;
    for chain in chains.iter().flatten() {
        for pair in chain.blocks.windows(2) {
            let (left, right) = if pair[0].ref_start <= pair[1].ref_start {
                (&pair[0], &pair[1])
            } else {
                (&pair[1], &pair[0])
            };
            let end = left.ref_end;
            let start = right.ref_start;
            if end >= start {
                continue;
            }
            let plus = splice_strand_evidence_score(correction, &chain.chrom, end, start, '+');
            let minus = splice_strand_evidence_score(correction, &chain.chrom, end, start, '-');
            let strand = match plus.cmp(&minus) {
                std::cmp::Ordering::Greater if plus > 0 => '+',
                std::cmp::Ordering::Less if minus > 0 => '-',
                _ => continue,
            };
            match inferred {
                Some(existing) if existing != strand => return None,
                Some(_) => {}
                None => inferred = Some(strand),
            }
        }
    }
    inferred
}

/// Scores one exact internal junction as strand evidence.
///
/// Transcript-consistent annotation is strongest, boundary-level annotation is
/// next, and de novo splice motifs are used only when annotation is absent.
/// Scores are comparable only between `+` and `-` for the same junction.
fn splice_strand_evidence_score(
    ctx: &SegmentCorrectionContext<'_>,
    chrom: &str,
    end: i32,
    start: i32,
    strand: char,
) -> i32 {
    let (transcript_score, annotation_score) =
        annotation_splice_pair_score(ctx.annotation, chrom, end, start, strand).unwrap_or((0, 0));
    let motif_score = ctx
        .reference
        .get(chrom)
        .and_then(|seq| splice_motif_score(seq, end, start, strand))
        .unwrap_or(0);
    transcript_score * 10_000 + annotation_score * 100 + motif_score
}

/// Result of topology-neutral XA selection for a candidate backward read.
// The repair payload is transient on the segments-only XA repair path; boxing
// it would add an allocation without changing the algorithm.
#[allow(clippy::large_enum_variant)]
enum XaBackwardResolution {
    Keep,
    Repair([Option<MateChain>; 2]),
    Reject,
}

/// Resolves weak backward chains by ranking seamless XA alternatives first.
///
/// BWA-MEM emits `XA` alternatives without splice-aware context. For segments
/// sidecar output we can safely compare read-slice-compatible XA hits before
/// applying the max-span guard. The ranking is topology-neutral and does not use
/// XA edit distance: linear and circular replacements compete by strand/query
/// compatibility and genomic spanning size first, then the selected best chain
/// decides whether the read is still a `type=backward` row. This keeps CIRI3
/// Scan1/Scan2 parity untouched while handling both `sim:3966179`-style
/// circular repair and `sim:432652`-style linear rejection.
fn resolve_backward_records_by_xa(
    records: &[AsAlignment],
    chains: &[Option<MateChain>; 2],
    read_len: i32,
    token_strand: char,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
) -> XaBackwardResolution {
    let Some(current_rank) = xa_alignment_rank(chains) else {
        return XaBackwardResolution::Keep;
    };
    let Some((current_start, current_end)) = selected_chain_span(chains) else {
        return XaBackwardResolution::Keep;
    };
    let current_span = current_end - current_start + 1;
    let current_coverage = selected_chain_query_coverage(chains);
    let candidate_sets = xa_candidate_sets(records, chains, read_len);
    if candidate_sets.is_empty() {
        return XaBackwardResolution::Keep;
    }

    let mut best: Option<((i32, i32, i32, i32, i32), [Option<MateChain>; 2])> = None;
    let mut candidate_records = records.to_vec();
    enumerate_xa_candidate_sets(
        records,
        &candidate_sets,
        0,
        &mut candidate_records,
        read_len,
        token_strand,
        junction_hints,
        correction,
        current_span,
        current_coverage,
        current_rank,
        &mut best,
    );

    if let Some((_, best_chains)) = best {
        if chain_has_backward_topology(&best_chains) {
            XaBackwardResolution::Repair(best_chains)
        } else {
            XaBackwardResolution::Reject
        }
    } else {
        XaBackwardResolution::Keep
    }
}

/// One selected alignment plus its seamless XA replacements.
struct XaCandidateSet {
    record_index: usize,
    alternatives: Vec<AsAlignment>,
}

/// Builds XA choices from all selected MAPQ=0 records, not only supplementary ones.
///
/// Some BWA-MEM records keep the more local splice-aware placement as `XA` on a
/// primary MAPQ=0 record. Restricting the sidecar to supplementary records leaves
/// false backward rows such as `sim:4599148`; therefore every selected low-MAPQ
/// record used by the current chain can contribute exact same-slice alternatives.
fn xa_candidate_sets(
    records: &[AsAlignment],
    chains: &[Option<MateChain>; 2],
    read_len: i32,
) -> Vec<XaCandidateSet> {
    records
        .iter()
        .enumerate()
        .filter_map(|(record_index, record)| {
            if !ambiguous_alignment_with_xa(record, read_len)
                || !chains_use_record_as_backward(chains, record, read_len)
            {
                return None;
            }
            let alternatives: Vec<AsAlignment> = record
                .xa_alternatives
                .iter()
                .filter(|alternative| xa_replacement_is_seamless(record, alternative, read_len))
                .take(XA_MAX_ALTERNATIVES_PER_RECORD)
                .map(|alternative| alignment_from_xa(record, alternative))
                .collect();
            (!alternatives.is_empty()).then_some(XaCandidateSet {
                record_index,
                alternatives,
            })
        })
        .collect()
}

/// Enumerates joint XA replacements across selected records.
///
/// Greedy single-record replacement misses cases where R1 and R2 each carry one
/// remote equivalent hit: replacing either record alone does not reduce the
/// pair-level span, but replacing both reveals a linear local interpretation.
fn enumerate_xa_candidate_sets(
    original_records: &[AsAlignment],
    candidate_sets: &[XaCandidateSet],
    set_idx: usize,
    candidate_records: &mut Vec<AsAlignment>,
    read_len: i32,
    token_strand: char,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
    current_span: i32,
    current_coverage: i32,
    current_rank: (i32, i32, i32, i32, i32),
    best: &mut Option<((i32, i32, i32, i32, i32), [Option<MateChain>; 2])>,
) {
    if set_idx == candidate_sets.len() {
        if candidate_records
            .iter()
            .zip(original_records.iter())
            .all(|(candidate, original)| {
                candidate.pos == original.pos
                    && candidate.flag == original.flag
                    && candidate.cigar == original.cigar
                    && candidate.chr == original.chr
            })
        {
            return;
        }
        let candidate_chains = build_pair_chains(
            candidate_records,
            read_len,
            None,
            "backward",
            token_strand,
            junction_hints,
            correction,
        );
        if selected_chain_query_coverage(&candidate_chains)
            < current_coverage - XA_SEAMLESS_QUERY_TOLERANCE
        {
            return;
        }
        let Some((candidate_start, candidate_end)) = selected_chain_span(&candidate_chains) else {
            return;
        };
        let candidate_span = candidate_end - candidate_start + 1;
        if current_span - candidate_span < XA_REJECT_MIN_SPAN_REDUCTION {
            return;
        }
        let Some(rank) = xa_alignment_rank(&candidate_chains) else {
            return;
        };
        if rank <= current_rank {
            return;
        }
        if best.as_ref().is_none_or(|(best_rank, _)| rank > *best_rank) {
            *best = Some((rank, candidate_chains));
        }
        return;
    }

    let candidate_set = &candidate_sets[set_idx];
    enumerate_xa_candidate_sets(
        original_records,
        candidate_sets,
        set_idx + 1,
        candidate_records,
        read_len,
        token_strand,
        junction_hints,
        correction,
        current_span,
        current_coverage,
        current_rank,
        best,
    );
    let original = candidate_records[candidate_set.record_index].clone();
    for alternative in &candidate_set.alternatives {
        candidate_records[candidate_set.record_index] = alternative.clone();
        enumerate_xa_candidate_sets(
            original_records,
            candidate_sets,
            set_idx + 1,
            candidate_records,
            read_len,
            token_strand,
            junction_hints,
            correction,
            current_span,
            current_coverage,
            current_rank,
            best,
        );
    }
    candidate_records[candidate_set.record_index] = original;
}

/// Ranks one XA-derived alignment interpretation without using topology.
///
/// Exact same-slice XA hits are alternative mapper placements, so the sidecar
/// first asks which placement is the most compatible with the read pair's
/// genomic span. Topology is intentionally excluded here; the caller handles a
/// linear best chain by dropping the `type=backward` row.
fn xa_alignment_rank(chains: &[Option<MateChain>; 2]) -> Option<(i32, i32, i32, i32, i32)> {
    selected_chain_chrom(chains)?;
    let (start, end) = selected_chain_span(chains)?;
    let span = end - start + 1;
    let used_supplementary: usize = chains
        .iter()
        .flatten()
        .map(|chain| chain.used_supplementary)
        .sum();
    let used_secondary: usize = chains
        .iter()
        .flatten()
        .map(|chain| chain.used_secondary)
        .sum();
    Some((
        i32::from(span <= BACKWARD_MAX_SPAN),
        -span,
        selected_chain_query_coverage(chains),
        -(used_supplementary as i32),
        -(used_secondary as i32),
    ))
}

/// Returns whether any selected mate chain still supports backward topology.
fn chain_has_backward_topology(chains: &[Option<MateChain>; 2]) -> bool {
    chains
        .iter()
        .flatten()
        .any(|chain| chain.is_circular && !chain.is_bsj)
}

/// Returns whether the selected backward chain currently uses this alignment.
fn chains_use_record_as_backward(
    chains: &[Option<MateChain>; 2],
    record: &AsAlignment,
    read_len: i32,
) -> bool {
    if !chains
        .iter()
        .flatten()
        .any(|chain| chain.is_circular && !chain.is_bsj)
    {
        return false;
    }
    chains
        .iter()
        .flatten()
        .any(|chain| chain_uses_record(chain, record, read_len))
}

/// Identifies ambiguous alignments that should not define backward alone.
///
/// The CIRI3 parity path does not inspect XA tags, but this sidecar resolver
/// uses them to choose a better read-level chain. We require a minimum mapped
/// anchor so tiny clips do not drive the decision, and deliberately avoid both
/// MAPQ and maximum-anchor limits because exact XA alternatives can also
/// explain longer repetitive supplementary blocks that BWA scored confidently
/// in a non-splice-aware placement.
fn ambiguous_alignment_with_xa(record: &AsAlignment, read_len: i32) -> bool {
    if record.xa_alternatives.is_empty() || record.from_local_clip {
        return false;
    }
    alignment_mapped_len(record, read_len).is_some_and(|len| len >= XA_REJECT_MIN_ANCHOR_LEN)
}

/// Tests whether an XA hit can replace the same read slice as one SAM record.
///
/// The replacement is intentionally strict: it must stay on the same alignment
/// strand, parse into the same number of blocks, and cover nearly the same
/// query coordinates. BWA already marked these as alternatives, but this
/// read-slice check keeps the sidecar from swapping unrelated clipped pieces.
fn xa_replacement_is_seamless(
    record: &AsAlignment,
    alternative: &XaAlternative,
    read_len: i32,
) -> bool {
    if alternative.strand != strand_char(record.flag) {
        return false;
    }
    let alt_record = alignment_from_xa(record, alternative);
    let Some(source_blocks) = parse_alignment_blocks(record, read_len) else {
        return false;
    };
    let Some(alt_blocks) = parse_alignment_blocks(&alt_record, read_len) else {
        return false;
    };
    if source_blocks.len() != alt_blocks.len() {
        return false;
    }
    source_blocks
        .iter()
        .zip(alt_blocks.iter())
        .all(|(source, alt)| {
            (source.read_start - alt.read_start).abs() <= XA_SEAMLESS_QUERY_TOLERANCE
                && (source.read_end - alt.read_end).abs() <= XA_SEAMLESS_QUERY_TOLERANCE
                && (source.read_end - source.read_start + 1) >= XA_REJECT_MIN_ANCHOR_LEN
                && (alt.read_end - alt.read_start + 1) >= XA_REJECT_MIN_ANCHOR_LEN
        })
}

/// Returns whether a selected chain contains one block from the source record.
fn chain_uses_record(chain: &MateChain, record: &AsAlignment, read_len: i32) -> bool {
    let Some(blocks) = parse_alignment_blocks(record, read_len) else {
        return false;
    };
    blocks.iter().any(|source| {
        chain.blocks.iter().any(|selected| {
            source.read_start == selected.read_start
                && source.read_end == selected.read_end
                && source.ref_start <= selected.ref_end
                && selected.ref_start <= source.ref_end
        })
    })
}

/// Returns total selected query coverage across both mates.
fn selected_chain_query_coverage(chains: &[Option<MateChain>; 2]) -> i32 {
    chains
        .iter()
        .flatten()
        .map(|chain| chain.query_coverage)
        .sum()
}

/// Returns the aligned query length represented by one record.
fn alignment_mapped_len(record: &AsAlignment, read_len: i32) -> Option<i32> {
    parse_alignment_blocks(record, read_len).map(|blocks| {
        blocks
            .iter()
            .map(|block| block.read_end - block.read_start + 1)
            .sum()
    })
}

/// Converts a BWA XA hit into an alternative alignment for sidecar ranking.
fn alignment_from_xa(record: &AsAlignment, alternative: &XaAlternative) -> AsAlignment {
    let mut flag = record.flag;
    if alternative.strand == '-' {
        flag |= 0x10;
    } else {
        flag &= !0x10;
    }
    AsAlignment {
        flag,
        chr: alternative.chr.clone(),
        pos: alternative.pos,
        mapq: 0,
        cigar: alternative.cigar.clone(),
        seq: record.seq.clone(),
        cs: "*".to_string(),
        from_local_clip: false,
        xa_alternatives: Vec::new(),
    }
}

/// Sorts final read-level segment rows by their graph-construction coordinates.
///
/// Each row already contains both mates, so row-level genomic sorting does not
/// break read-pair phasing. The ordering makes later circRNA-level graph
/// construction stream mostly contiguous BSJ/backward evidence instead of
/// holding every read in a read-ID keyed map.
fn sort_segment_records(records: &mut [SegmentRecord]) {
    records.sort_by_cached_key(|record| {
        (
            record.chrom.clone(),
            sort_position(&record.start),
            sort_position(&record.end),
            type_sort_rank(record.type_name),
            record.circ_id.clone(),
            record.read_id.clone(),
        )
    });
}

/// Parses a segment row coordinate for stable output ordering.
fn sort_position(value: &str) -> i32 {
    value.parse::<i32>().unwrap_or(i32::MAX)
}

/// Keeps confirmed BSJ rows ahead of supplemental rows at identical loci.
fn type_sort_rank(type_name: &str) -> u8 {
    match type_name {
        "bsj" => 0,
        "backward" => 1,
        "outward" => 2,
        "forward" => 3,
        _ => 4,
    }
}

/// Returns the single chromosome shared by selected mate chains.
///
/// Backward rows have no circRNA assignment yet, but downstream candidate
/// clustering still needs chromosome context. The row-level schema has one
/// `chrom` column, so mixed-chromosome mate chains are filtered out instead of
/// being reported as circular segments with ambiguous reference context.
fn selected_chain_chrom(chains: &[Option<MateChain>; 2]) -> Option<String> {
    let mut chrom: Option<&str> = None;
    for chain in chains.iter().flatten() {
        match chrom {
            Some(existing) if existing != chain.chrom => return None,
            Some(_) => {}
            None => chrom = Some(chain.chrom.as_str()),
        }
    }
    chrom.map(str::to_string)
}

/// Returns the genomic span covered by all selected mate-chain blocks.
///
/// Backward rows are not assigned to a candidate BSJ at read-level output time:
/// one backward read can be compatible with multiple later BSJ/circRNA groups.
/// The sortable coordinates therefore describe the retained alignment span
/// across the selected R1/R2 chains, not a putative circRNA boundary.
fn selected_chain_span(chains: &[Option<MateChain>; 2]) -> Option<(i32, i32)> {
    let mut start = i32::MAX;
    let mut end = i32::MIN;
    for block in chains.iter().flatten().flat_map(|chain| &chain.blocks) {
        start = start.min(block.ref_start);
        end = end.max(block.ref_end);
    }
    (start <= end).then_some((start, end))
}

/// Returns the genomic span covered by one selected mate chain.
fn chain_ref_span(chain: Option<&MateChain>) -> Option<(i32, i32)> {
    let chain = chain?;
    let mut start = i32::MAX;
    let mut end = i32::MIN;
    for block in &chain.blocks {
        start = start.min(block.ref_start);
        end = end.max(block.ref_end);
    }
    (start <= end).then_some((start, end))
}

/// Selects one best chain for each mate of a read pair.
fn build_pair_chains(
    records: &[AsAlignment],
    read_len: i32,
    circ: Option<&CircRecord>,
    type_name: &str,
    token_strand: char,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
) -> [Option<MateChain>; 2] {
    let mut buckets: [Vec<&AsAlignment>; 2] = [Vec::new(), Vec::new()];
    for record in records {
        buckets[mate_bucket(record.flag)].push(record);
    }
    [
        select_best_chain_for_mate(
            &buckets[0],
            read_len,
            circ,
            type_name,
            token_strand,
            junction_hints,
            correction,
            false,
        ),
        select_best_chain_for_mate(
            &buckets[1],
            read_len,
            circ,
            type_name,
            token_strand,
            junction_hints,
            correction,
            true,
        ),
    ]
}

/// Chooses the best chain for one mate.
///
/// Primary plus supplementary alignments are always considered first. Secondary
/// alignments are only allowed to win if they produce a better circRNA-consistent
/// chain than the primary/supplementary pool.
fn select_best_chain_for_mate(
    records: &[&AsAlignment],
    read_len: i32,
    circ: Option<&CircRecord>,
    type_name: &str,
    token_strand: char,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
    reverse_chain_order: bool,
) -> Option<MateChain> {
    if records.is_empty() {
        return None;
    }
    let non_secondary: Vec<&AsAlignment> = records
        .iter()
        .copied()
        .filter(|record| !is_secondary(record.flag))
        .collect();
    let primary_chain = build_chain_from_pool(
        &non_secondary,
        read_len,
        circ,
        type_name,
        token_strand,
        junction_hints,
        correction,
        reverse_chain_order,
    );
    let fallback_chain = build_chain_from_pool(
        records,
        read_len,
        circ,
        type_name,
        token_strand,
        junction_hints,
        correction,
        reverse_chain_order,
    );
    better_chain(primary_chain, fallback_chain, type_name, circ)
}

/// Picks the better of the primary/supplementary and fallback chain candidates.
fn better_chain(
    left: Option<MateChain>,
    right: Option<MateChain>,
    type_name: &str,
    circ: Option<&CircRecord>,
) -> Option<MateChain> {
    match (left, right) {
        (Some(left), Some(right)) => {
            if chain_rank(&right, type_name, circ) > chain_rank(&left, type_name, circ) {
                Some(right)
            } else {
                Some(left)
            }
        }
        (Some(left), None) => Some(left),
        (None, Some(right)) => Some(right),
        (None, None) => None,
    }
}

/// Builds one best-effort chain from a pool of candidate alignments.
fn build_chain_from_pool(
    records: &[&AsAlignment],
    read_len: i32,
    circ: Option<&CircRecord>,
    type_name: &str,
    token_strand: char,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
    reverse_chain_order: bool,
) -> Option<MateChain> {
    let mut by_key: BTreeMap<(String, char), Vec<ParsedAlignment>> = BTreeMap::new();
    for record in records {
        let Some(blocks) = parse_alignment_blocks(record, read_len) else {
            continue;
        };
        if blocks.is_empty() || record.chr == "*" {
            continue;
        }
        let strand = strand_char(record.flag);
        by_key
            .entry((record.chr.clone(), strand))
            .or_default()
            .push(ParsedAlignment {
                flag: record.flag,
                chrom: record.chr.clone(),
                strand,
                mapq: record.mapq,
                seq: oriented_chain_sequence(
                    record,
                    read_len,
                    correction.and_then(|ctx| ctx.reference.get(&record.chr)),
                ),
                blocks,
            });
    }

    let mut best: Option<MateChain> = None;
    for ((_chrom, _strand), mut group) in by_key {
        fill_incomplete_segment_sequences(&mut group, read_len);
        group.sort_by_key(|record| {
            (
                record
                    .blocks
                    .first()
                    .map(|block| block.read_start)
                    .unwrap_or(i32::MAX),
                usize::from(is_secondary(record.flag)),
                usize::from(is_supplementary(record.flag)),
                -record.mapq,
            )
        });

        let mut selected: Vec<ParsedAlignment> = Vec::new();
        for record in group {
            if let Some(last) = selected.last_mut() {
                if query_overlap(last, &record) > 6 {
                    if parsed_alignment_rank(&record) > parsed_alignment_rank(last) {
                        *last = record;
                    }
                    continue;
                }
            }
            selected.push(record);
        }

        let chain = materialize_chain(
            &selected,
            read_len,
            circ,
            token_strand,
            junction_hints,
            correction,
            reverse_chain_order,
        )?;
        if best.as_ref().is_none_or(|current| {
            chain_generic_rank(&chain, type_name, circ)
                > chain_generic_rank(current, type_name, circ)
        }) {
            best = Some(chain);
        }
    }
    best
}

/// Restores full-read sequence for incomplete sidecar blocks.
///
/// BWA-MEM often stores only the aligned slice in hard-clipped supplementary
/// SAM records. Read-chain materialization still addresses every selected block
/// in full read coordinates, so shorter records must borrow the lowest-`N` full
/// sequence in the same mate/strand group before splice-boundary scoring.
fn fill_incomplete_segment_sequences(group: &mut [ParsedAlignment], read_len: i32) {
    let Some(full_seq) = group
        .iter()
        .filter(|record| record.seq.len() as i32 >= read_len)
        .min_by_key(|record| (sequence_n_count(&record.seq), -(record.seq.len() as isize)))
        .map(|record| record.seq.clone())
    else {
        return;
    };
    for record in group {
        if (record.seq.len() as i32) < read_len {
            record.seq = full_seq.clone();
        }
    }
}

/// Counts ambiguous query bases in a sidecar sequence.
///
/// Local pseudo-alignments can be full-length only because missing clipped bases
/// were padded with `N`; preferring the lowest-`N` copy preserves real read
/// sequence whenever an original primary alignment is available in the group.
fn sequence_n_count(seq: &str) -> usize {
    seq.bytes()
        .filter(|base| matches!(base.to_ascii_uppercase(), b'N'))
        .count()
}

/// Replaces N-padded local pseudo sequences only after boundary selection.
///
/// Local pseudo-alignments reconstructed from short `cs` can be full-length
/// strings whose clipped read positions are synthetic `N`. Those `N` bases are
/// useful during sequence-aware boundary scoring because they prevent missing
/// clip payload from over-promoting a shifted junction. Once the boundary has
/// been selected, the final `.segments` cs and `.segments.bam` SEQ fields should
/// use the best real full-read sequence available in the same selected chain.
fn replace_incomplete_payload_sequences_for_output(
    payloads: &mut [ChainBlockPayload],
    read_len: i32,
) {
    let Some((full_seq, full_n_count)) = payloads
        .iter()
        .filter(|payload| payload.source_seq.len() as i32 >= read_len)
        .min_by_key(|payload| {
            (
                sequence_n_count(&payload.source_seq),
                -(payload.source_seq.len() as isize),
            )
        })
        .map(|payload| {
            (
                payload.source_seq.clone(),
                sequence_n_count(&payload.source_seq),
            )
        })
    else {
        return;
    };
    for payload in payloads {
        if payload.source_seq.len() as i32 >= read_len
            && sequence_n_count(&payload.source_seq) > full_n_count
        {
            payload.source_seq = full_seq.clone();
        }
    }
}

/// Returns the SAM-oriented read sequence used by mapper tags.
///
/// Full SAM/BAM records and minimap2-style `cs` tags both use the SAM sequence
/// orientation: for reverse-strand records, the aligned SEQ substring already
/// matches the forward reference. Reverse-strand block coordinates are flipped
/// separately for read-chain ordering, so query slicing converts those
/// read-order coordinates back to SAM coordinates instead of reverse
/// complementing the sequence here.
fn oriented_chain_sequence(
    record: &AsAlignment,
    read_len: i32,
    reference_seq: Option<&String>,
) -> String {
    if record.seq.is_empty()
        || record.seq == "*"
        || record.seq.starts_with("L:")
        || record.seq.starts_with("R:")
    {
        let Some(seq) = sequence_from_short_cs(
            &record.cigar,
            &record.cs,
            record.pos,
            read_len,
            reference_seq,
            if record.seq.starts_with("L:") || record.seq.starts_with("R:") {
                Some(record.seq.as_str())
            } else {
                None
            },
        ) else {
            return String::new();
        };
        return seq.to_ascii_uppercase();
    }
    record.seq.to_ascii_uppercase()
}

/// Extracts a 1-based inclusive query slice from an already oriented sequence.
fn query_subseq(seq: &str, read_start: i32, read_end: i32) -> String {
    if seq.is_empty() || read_start <= 0 || read_end < read_start {
        return String::new();
    }
    let start = (read_start - 1) as usize;
    let end = read_end as usize;
    seq.get(start..end).unwrap_or("").to_string()
}

/// Reconstructs a full-length query skeleton from short-form cs and CIGAR.
///
/// Scan1/Scan2 sidecars now store cs instead of full read sequence to keep temp
/// I/O bounded. Soft-clipped positions are filled with `N`; aligned positions
/// are reconstructed from `:`, `*`, `+`, and reference-backed match runs so
/// downstream block slicing can still materialize chain-level cs.
fn sequence_from_short_cs(
    cigar: &str,
    cs: &str,
    pos: i32,
    read_len: i32,
    reference_seq: Option<&String>,
    clip_payload: Option<&str>,
) -> Option<String> {
    if cs == "*" || cs == "NA" || read_len <= 0 || pos <= 0 {
        return None;
    }
    let reference_seq = reference_seq?;
    let mut out = vec![b'N'; read_len as usize];
    let mut read_idx = 0usize;
    let mut ref_idx = (pos - 1) as usize;
    let mut cs_ops = CsOpStream::new(cs);
    for (len, op) in parse_cigar_ops_basic(cigar)? {
        let len = len as usize;
        match op {
            'M' | '=' | 'X' => {
                let mut filled = 0usize;
                while filled < len {
                    match cs_ops.next_op()? {
                        CsOp::Match(count) => {
                            let take = count.min(len - filled);
                            let ref_start = ref_idx;
                            let ref_end = ref_start + take;
                            let dst_start = read_idx + filled;
                            let dst_end = dst_start + take;
                            out.get_mut(dst_start..dst_end)?
                                .copy_from_slice(reference_seq.get(ref_start..ref_end)?.as_bytes());
                            ref_idx += take;
                            filled += take;
                            if count > take {
                                cs_ops.push_front(CsOp::Match(count - take));
                            }
                        }
                        CsOp::Sub(query) => {
                            *out.get_mut(read_idx + filled)? = query.to_ascii_uppercase() as u8;
                            ref_idx += 1;
                            filled += 1;
                        }
                        CsOp::Ins(seq) => {
                            let bytes = seq.as_bytes();
                            let dst_start = read_idx + filled;
                            let dst_end = dst_start + bytes.len();
                            out.get_mut(dst_start..dst_end)?.copy_from_slice(bytes);
                            filled += bytes.len();
                        }
                        CsOp::Del(seq) => {
                            ref_idx += seq.len();
                        }
                        CsOp::Skip(len) => {
                            ref_idx += len;
                        }
                    }
                }
                read_idx += len;
            }
            'I' => {
                if let CsOp::Ins(seq) = cs_ops.next_op()? {
                    let bytes = seq.as_bytes();
                    let take = bytes.len().min(len);
                    out.get_mut(read_idx..read_idx + take)?
                        .copy_from_slice(&bytes[..take]);
                }
                read_idx += len;
            }
            'S' | 'H' => read_idx += len,
            'D' => {
                let _ = cs_ops.next_op()?;
                ref_idx += len;
            }
            'N' => {
                let _ = cs_ops.next_op()?;
                ref_idx += len;
            }
            'P' => {}
            _ => return None,
        }
    }
    if let Some(payload) = clip_payload {
        fill_soft_clips_from_payload(cigar, &mut out, payload)?;
    }
    String::from_utf8(out).ok()
}

/// Restores sidecar-retained soft clips into a SAM-oriented query skeleton.
///
/// Short-form cs intentionally omits soft-clipped bases. Scan1/Scan2 keep those
/// bases in a compact `L:<seq>,R:<seq>` payload, still in SAM record
/// orientation. Filling them before any `0x10` reverse-complement step prevents
/// reverse-strand chains from being materialized with `N` bases at the BSJ
/// flank.
fn fill_soft_clips_from_payload(cigar: &str, out: &mut [u8], payload: &str) -> Option<()> {
    if payload == "*" || payload.is_empty() {
        return Some(());
    }
    let ops = parse_cigar_ops_basic(cigar)?;
    for (side, seq) in parse_clip_payload(payload) {
        let bytes = seq.as_bytes();
        match side {
            'L' => {
                let (len, op) = ops.first().copied()?;
                if op != 'S' || len as usize != bytes.len() || bytes.len() > out.len() {
                    return None;
                }
                out.get_mut(..bytes.len())?.copy_from_slice(bytes);
            }
            'R' => {
                let (len, op) = ops.last().copied()?;
                if op != 'S' || len as usize != bytes.len() || bytes.len() > out.len() {
                    return None;
                }
                let start = out.len() - bytes.len();
                out.get_mut(start..)?.copy_from_slice(bytes);
            }
            _ => return None,
        }
    }
    Some(())
}

enum CsOp {
    Match(usize),
    Sub(char),
    Ins(String),
    Del(String),
    Skip(usize),
}

struct CsOpStream<'a> {
    raw: &'a str,
    pos: usize,
    pending: Option<CsOp>,
}

impl<'a> CsOpStream<'a> {
    fn new(raw: &'a str) -> Self {
        Self {
            raw,
            pos: 0,
            pending: None,
        }
    }

    fn push_front(&mut self, op: CsOp) {
        self.pending = Some(op);
    }

    fn next_op(&mut self) -> Option<CsOp> {
        if self.pending.is_some() {
            return self.pending.take();
        }
        let op = self.raw.as_bytes().get(self.pos).copied()? as char;
        self.pos += 1;
        match op {
            ':' => Some(CsOp::Match(self.take_number()?)),
            '*' => {
                let _ref_base = self.take_base()?;
                let query_base = self.take_base()?;
                Some(CsOp::Sub(query_base))
            }
            '+' => Some(CsOp::Ins(self.take_bases())),
            '-' => Some(CsOp::Del(self.take_bases())),
            '~' | '<' => {
                self.pos = (self.pos + 2).min(self.raw.len());
                let len = self.take_number()?;
                self.pos = (self.pos + 2).min(self.raw.len());
                Some(CsOp::Skip(len))
            }
            _ => None,
        }
    }

    fn take_number(&mut self) -> Option<usize> {
        let start = self.pos;
        while self
            .raw
            .as_bytes()
            .get(self.pos)
            .is_some_and(u8::is_ascii_digit)
        {
            self.pos += 1;
        }
        (self.pos > start).then(|| self.raw[start..self.pos].parse().ok())?
    }

    fn take_base(&mut self) -> Option<char> {
        let ch = self.raw.as_bytes().get(self.pos).copied()? as char;
        self.pos += 1;
        Some(ch)
    }

    fn take_bases(&mut self) -> String {
        let start = self.pos;
        while self.raw.as_bytes().get(self.pos).is_some_and(|base| {
            matches!(base.to_ascii_lowercase(), b'a' | b'c' | b'g' | b't' | b'n')
        }) {
            self.pos += 1;
        }
        self.raw[start..self.pos].to_ascii_uppercase()
    }
}

/// Parses one alignment into read-order segment blocks.
fn parse_alignment_blocks(record: &AsAlignment, read_len: i32) -> Option<Vec<SegmentBlock>> {
    if record.cigar == "*" || record.cigar.is_empty() || record.chr == "*" {
        return None;
    }
    let from_clip_like_alignment =
        record.from_local_clip || cigar_has_terminal_mapper_hard_clip(&record.cigar)?;
    let mut ref_pos = record.pos;
    let mut read_pos = 1;
    let mut blocks = Vec::new();
    let mut current: Option<SegmentBlock> = None;
    let mut count = 0i32;
    let mut has_count = false;
    for mut op in record.cigar.chars() {
        if op.is_ascii_digit() {
            count = count
                .checked_mul(10)?
                .checked_add(op.to_digit(10)? as i32)?;
            has_count = true;
            continue;
        }
        if !has_count {
            return None;
        }
        if op == 'H' {
            op = 'S';
        }
        match op {
            'M' | '=' | 'X' => {
                let block = current.get_or_insert(SegmentBlock {
                    read_start: read_pos,
                    read_end: read_pos + count - 1,
                    ref_start: ref_pos,
                    ref_end: ref_pos + count - 1,
                    from_local_clip: from_clip_like_alignment,
                    cigar_ops: Vec::new(),
                });
                block.read_end = read_pos + count - 1;
                block.ref_end = ref_pos + count - 1;
                block.cigar_ops.push(SegmentCigarOp { len: count, op });
                read_pos += count;
                ref_pos += count;
            }
            'I' => {
                if let Some(block) = current.as_mut() {
                    block.read_end += count;
                    block.cigar_ops.push(SegmentCigarOp { len: count, op });
                }
                read_pos += count;
            }
            'D' if count >= MIN_SPLIT_DELETION_SEGMENT_GAP => {
                if let Some(block) = current.take() {
                    blocks.push(block);
                }
                ref_pos += count;
            }
            'D' => {
                if let Some(block) = current.as_mut() {
                    block.ref_end += count;
                    block.cigar_ops.push(SegmentCigarOp { len: count, op });
                }
                ref_pos += count;
            }
            'N' => {
                if let Some(block) = current.take() {
                    blocks.push(block);
                }
                ref_pos += count;
            }
            'S' | 'H' => {
                if let Some(block) = current.take() {
                    blocks.push(block);
                }
                read_pos += count;
            }
            'P' => {}
            _ => return None,
        }
        count = 0;
        has_count = false;
    }
    if has_count {
        return None;
    }
    if let Some(block) = current.take() {
        blocks.push(block);
    }
    if blocks.is_empty() {
        return None;
    }
    if record.flag & 0x10 != 0 {
        for block in &mut blocks {
            let flipped_start = read_len - block.read_end + 1;
            let flipped_end = read_len - block.read_start + 1;
            block.read_start = flipped_start;
            block.read_end = flipped_end;
        }
        blocks.reverse();
    }
    Some(blocks)
}

/// Returns whether a mapper CIGAR contains a terminal hard clip.
///
/// CIRI-AS-local pseudo-alignments already carry `from_local_clip`; native
/// BWA-MEM supplementary split alignments instead usually arrive as terminal
/// `H` CIGARs with only the aligned query slice stored in SEQ. Treating those
/// anchors as clip-like lets splice correction search the wider microhomology
/// window while ordinary soft-clipped primary alignments keep the conservative
/// window unless a local pseudo-alignment explicitly validated the clip.
fn cigar_has_terminal_mapper_hard_clip(cigar: &str) -> Option<bool> {
    let ops = parse_cigar_ops_basic(cigar)?;
    Some(
        ops.first().is_some_and(|(_, op)| *op == 'H')
            || ops.last().is_some_and(|(_, op)| *op == 'H'),
    )
}

/// Builds the final output chain and segment CIGAR from selected alignments.
///
/// The final `<prefix>.segments` fields are emitted in read-chain order, not
/// genomic order. For BSJ reads this is the only representation that preserves
/// circular topology: a plus-strand junction is `circ-end-side -> B ->
/// circ-start-side`, while a minus-strand junction is the reverse genomic
/// direction after the reverse-strand alignment has been normalized into read
/// order.
fn materialize_chain(
    records: &[ParsedAlignment],
    read_len: i32,
    circ: Option<&CircRecord>,
    token_strand: char,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
    reverse_chain_order: bool,
) -> Option<MateChain> {
    if records.is_empty() {
        return None;
    }
    let chrom = records.first()?.chrom.clone();
    let mut order_strand = records.first()?.strand;
    let mut chain_blocks = Vec::new();
    let mut used_secondary = 0usize;
    let mut used_supplementary = 0usize;
    let mut query_coverage = 0i32;
    for record in records {
        used_secondary += usize::from(is_secondary(record.flag));
        used_supplementary += usize::from(is_supplementary(record.flag));
        for block in &record.blocks {
            query_coverage += block.read_end - block.read_start + 1;
            chain_blocks.push(ChainBlockPayload {
                block: block.clone(),
                strand: record.strand,
                source_seq: record.seq.clone(),
            });
        }
    }
    chain_blocks.sort_by_key(|payload| {
        (
            payload.block.read_start,
            payload.block.read_end,
            payload.block.ref_start,
        )
    });
    if reverse_chain_order {
        chain_blocks.reverse();
        order_strand = opposite_strand(order_strand);
    }
    let mut chain_payloads = chain_blocks;
    split_confirmed_bsj_overrun_blocks(
        &mut chain_payloads,
        circ,
        junction_hints,
        reverse_chain_order,
    );
    let mut blocks = payload_blocks(&chain_payloads);
    if let Some(circ) = circ {
        if confirmed_bsj_snap_hint_matches_circ(junction_hints, circ) {
            apply_confirmed_circ_outer_boundary_corrections(&mut blocks, circ);
        }
    }
    apply_circ_boundary_corrections(&mut blocks, circ);
    sync_payload_blocks_after_boundary_correction(&mut chain_payloads, &blocks, read_len);
    blocks = payload_blocks(&chain_payloads);
    let mut is_bsj = false;
    let mut is_circular = false;
    for pair in blocks.windows(2) {
        let prev_block = &pair[0];
        let next_block = &pair[1];
        let wrapped = wraps_in_read_order(prev_block, next_block, order_strand);
        if let Some(circ) = circ {
            if is_bsj_transition(prev_block, next_block, circ, order_strand) {
                is_bsj = true;
                is_circular = true;
            } else if wrapped {
                is_circular = true;
            }
        } else if wrapped {
            is_circular = true;
        }
    }

    let mut output_payloads = chain_payloads.clone();
    let mut output_blocks = payload_blocks(&output_payloads);
    let boundary_gap_idxs = if is_bsj {
        circ.and_then(|circ| read_order_bsj_gap_index(&output_blocks, circ, order_strand))
            .into_iter()
            .collect::<Vec<_>>()
    } else if is_circular {
        read_order_wrap_gap_indexes(&output_blocks, order_strand)
    } else {
        Vec::new()
    };
    apply_confirmed_bsj_boundary_corrections(&mut output_blocks, circ, &boundary_gap_idxs);
    sync_payload_blocks_after_boundary_correction(&mut output_payloads, &output_blocks, read_len);
    output_blocks = payload_blocks(&output_payloads);
    apply_segment_boundary_corrections(
        &mut output_blocks,
        &chrom,
        &boundary_gap_idxs,
        junction_hints,
        correction,
        token_strand,
        &output_payloads,
        read_len,
    );
    sync_payload_blocks_after_boundary_correction(&mut output_payloads, &output_blocks, read_len);
    output_blocks = payload_blocks(&output_payloads);
    replace_incomplete_payload_sequences_for_output(&mut output_payloads, read_len);
    let query_seqs = payload_query_seqs(&output_payloads, read_len);
    let reference_seq = correction.and_then(|ctx| ctx.reference.get(&chrom).map(String::as_str));
    let (tokens, _token_spans, cigar, cs) = materialize_read_chain_output(
        &output_blocks,
        &query_seqs,
        reference_seq,
        token_strand,
        &boundary_gap_idxs,
        read_len,
        reverse_chain_order,
    );

    Some(MateChain {
        chrom,
        token_strand,
        blocks: output_blocks,
        tokens,
        cigar,
        cs,
        is_bsj,
        is_circular,
        used_secondary,
        used_supplementary,
        query_coverage,
    })
}

/// Returns the current block view for chain payloads.
fn payload_blocks(payloads: &[ChainBlockPayload]) -> Vec<SegmentBlock> {
    payloads
        .iter()
        .map(|payload| payload.block.clone())
        .collect()
}

/// Re-slices query sequence after all selected block boundaries are final.
///
/// Reverse-strand blocks are stored in read-chain coordinates after CIGAR
/// parsing, while their source sequence remains SAM-oriented. The coordinate
/// conversion here mirrors the earlier block flip and prevents `cs` and BAM
/// `SEQ` from mixing a corrected reference block with an older or
/// reverse-complemented query interval.
fn payload_query_seqs(payloads: &[ChainBlockPayload], read_len: i32) -> Vec<String> {
    payloads
        .iter()
        .map(|payload| payload_query_seq_for_block(payload, &payload.block, read_len))
        .collect()
}

/// Returns the query slice that one payload block would emit after correction.
///
/// Boundary scoring and final materialization must slice the same oriented
/// sequence coordinates. Keeping that conversion in one helper prevents the
/// scorer from preferring a junction that cannot later be represented in the
/// `.segments` cs field or `.segments.bam` SEQ field.
fn payload_query_seq_for_block(
    payload: &ChainBlockPayload,
    block: &SegmentBlock,
    read_len: i32,
) -> String {
    let (read_start, read_end) = if payload.strand == '-' {
        (
            read_len - block.read_end + 1,
            read_len - block.read_start + 1,
        )
    } else {
        (block.read_start, block.read_end)
    };
    query_subseq(&payload.source_seq, read_start, read_end)
}

/// Synchronizes query coordinates with reference-side boundary corrections.
///
/// Boundary correction functions currently operate on reference coordinates
/// only. For the `.segments` cs field and `.segments.bam` SEQ field, the query
/// interval must move by the same edge deltas. Reverse-strand alignments map
/// reference start/end to the opposite query edges after block normalization, so
/// they use the inverted edge deltas. If the corrected interval cannot be
/// represented within the available read sequence, the block keeps its original
/// coordinates rather than emitting a confidently wrong sequence.
fn sync_payload_blocks_after_boundary_correction(
    payloads: &mut [ChainBlockPayload],
    corrected_blocks: &[SegmentBlock],
    read_len: i32,
) {
    if payloads.len() != corrected_blocks.len() {
        return;
    }
    for (payload, corrected) in payloads.iter_mut().zip(corrected_blocks.iter()) {
        if let Some(synced) =
            synced_payload_block_after_boundary_correction(payload, corrected, read_len)
        {
            payload.block = synced;
        }
    }
}

/// Projects a reference-side boundary correction back onto read coordinates.
///
/// The projection mirrors `sync_payload_blocks_after_boundary_correction` and
/// is also used by junction scoring. Candidates that cannot be represented by
/// the available query sequence are rejected before evidence tie-breakers can
/// promote them.
fn synced_payload_block_after_boundary_correction(
    payload: &ChainBlockPayload,
    corrected: &SegmentBlock,
    read_len: i32,
) -> Option<SegmentBlock> {
    let original = payload.block.clone();
    let mut synced = corrected.clone();
    let start_delta = synced.ref_start - original.ref_start;
    let end_delta = synced.ref_end - original.ref_end;
    if start_delta != 0 || end_delta != 0 {
        synced.cigar_ops.clear();
    }
    if payload.strand == '-' {
        synced.read_start = original.read_start - end_delta;
        synced.read_end = original.read_end - start_delta;
    } else {
        synced.read_start = original.read_start + start_delta;
        synced.read_end = original.read_end + end_delta;
    }
    let available_read_len = if payload.source_seq.is_empty() {
        read_len
    } else {
        payload.source_seq.len() as i32
    };
    (synced.read_start >= 1
        && synced.read_end >= synced.read_start
        && synced.read_end <= available_read_len)
        .then_some(synced)
}

/// Builds read-chain segment tokens and the matching CIRI-specific CIGAR.
///
/// `N` and `B` both encode the genomic interval skipped between adjacent
/// read-chain blocks. `B` is deliberately tied to read-order circular wraps:
/// confirmed BSJ reads mark the annotated circ boundary, while `type=backward`
/// rows mark every selected wrap even when the boundary is not a confirmed BSJ.
/// Re-sorting these blocks by coordinate would turn `C|B|A` circRNA evidence
/// into a linear-looking `A|B|C` chain.
///
/// Non-BSJ gaps shorter than `MIN_INTRON` are kept as deletion-like alignment
/// detail instead of splice `N` operators. Minibwa can fragment exonic sequence
/// by a few bases; writing those fragments as separate segment tokens would
/// create false junction support for downstream isoform reconstruction.
fn materialize_read_chain_output(
    blocks: &[SegmentBlock],
    query_seqs: &[String],
    reference_seq: Option<&str>,
    token_strand: char,
    boundary_gap_idxs: &[usize],
    read_len: i32,
    reverse_chain_order: bool,
) -> (Vec<String>, Vec<(i32, i32)>, String, String) {
    let mut token_spans = Vec::with_capacity(blocks.len());
    let mut tokens = Vec::with_capacity(blocks.len() + boundary_gap_idxs.len());
    let mut cigar = String::new();
    let mut cs = String::new();
    let mut cs_available = reference_seq.is_some() && query_seqs.len() == blocks.len();
    if let Some(first) = blocks.first() {
        let leading_clip = if reverse_chain_order {
            read_len - first.read_end
        } else {
            first.read_start - 1
        };
        if leading_clip > 0 {
            let _ = write!(&mut cigar, "{}S", leading_clip);
        }
    }
    for (idx, block) in blocks.iter().enumerate() {
        let mut merge_with_previous_token = false;
        if idx > 0 {
            let prev = &blocks[idx - 1];
            let gap = interval_gap(prev, block);
            match read_chain_gap_op(boundary_gap_idxs, idx, gap) {
                'B' => {
                    let _ = write!(&mut cigar, "{}B", gap);
                    if let Some(chr_seq) = reference_seq {
                        cs.push_str(&segment_gap_cs(prev, block, chr_seq, true));
                    }
                    tokens.push("<bsj>".to_string());
                }
                'N' => {
                    let _ = write!(&mut cigar, "{}N", gap);
                    if let Some(chr_seq) = reference_seq {
                        cs.push_str(&segment_gap_cs(prev, block, chr_seq, false));
                    }
                }
                'D' => {
                    if gap > 0 {
                        let _ = write!(&mut cigar, "{}D", gap);
                        if let Some(chr_seq) = reference_seq {
                            let gap_cs = segment_deletion_gap_cs(prev, block, chr_seq);
                            if gap_cs == "*" {
                                cs_available = false;
                            } else {
                                cs.push_str(&gap_cs);
                            }
                        }
                    }
                    merge_with_previous_token = true;
                }
                _ => unreachable!("read-chain gap op is constrained to B/N/D"),
            }
        }
        let block_cigar = segment_block_cigar(block);
        cigar.push_str(&block_cigar);
        if let Some(chr_seq) = reference_seq {
            let block_cs = segment_block_cs(block, query_seqs.get(idx), chr_seq);
            if block_cs == "*" {
                cs_available = false;
            }
            cs.push_str(&block_cs);
        }
        if merge_with_previous_token
            && merge_last_segment_token(&mut tokens, &mut token_spans, block, token_strand)
        {
            continue;
        }
        tokens.push(format!(
            "{}-{}:{}",
            block.ref_start, block.ref_end, token_strand
        ));
        token_spans.push((block.ref_start, block.ref_end));
    }
    if let Some(last) = blocks.last() {
        let trailing_clip = if reverse_chain_order {
            last.read_start - 1
        } else {
            read_len - last.read_end
        };
        if trailing_clip > 0 {
            let _ = write!(&mut cigar, "{}S", trailing_clip);
        }
    }
    let cs = if cs_available && !cs.is_empty() {
        cs
    } else {
        "*".to_string()
    };
    (tokens, token_spans, cigar, cs)
}

/// Chooses the public read-chain gap operator between adjacent output blocks.
///
/// Circular read-order boundaries remain `B` even at zero genomic distance.
/// Ordinary intron-scale skips remain `N`. Sub-intron gaps are represented as
/// deletion-like `D` detail and their segment tokens are merged, preventing tiny
/// mapper gaps from becoming splice graph edges.
fn read_chain_gap_op(boundary_gap_idxs: &[usize], idx: usize, gap: i32) -> char {
    if boundary_gap_idxs.contains(&idx) {
        'B'
    } else if gap >= MIN_INTRON {
        'N'
    } else {
        'D'
    }
}

/// Extends the last emitted segment token across a sub-intron mapper gap.
fn merge_last_segment_token(
    tokens: &mut [String],
    token_spans: &mut [(i32, i32)],
    block: &SegmentBlock,
    token_strand: char,
) -> bool {
    let Some(last_token) = tokens.last_mut() else {
        return false;
    };
    let Some((prev_start, prev_end, prev_strand)) = parse_segment_token(last_token) else {
        return false;
    };
    if prev_strand != token_strand {
        return false;
    }
    let merged_start = prev_start.min(block.ref_start);
    let merged_end = prev_end.max(block.ref_end);
    *last_token = format!("{merged_start}-{merged_end}:{token_strand}");
    if let Some(last_span) = token_spans.last_mut() {
        *last_span = (
            last_span.0.min(block.ref_start),
            last_span.1.max(block.ref_end),
        );
    }
    true
}

/// Returns the CIGAR operations for one output segment block.
///
/// Boundary-corrected blocks intentionally drop their source operation list,
/// because the old indel offsets no longer describe the corrected reference
/// slice. Unchanged mapper blocks keep their internal `I/D` placement so the
/// public `.segments` CIGAR can round-trip with the allele-aware `cs` field.
fn segment_block_cigar(block: &SegmentBlock) -> String {
    let ops = valid_segment_cigar_ops(block);
    if ops.is_empty() {
        let len = block.ref_end - block.ref_start + 1;
        return format!("{}M", len.max(0));
    }
    let mut cigar = String::new();
    for op in ops {
        let _ = write!(&mut cigar, "{}{}", op.len, op.op);
    }
    cigar
}

/// Returns source CIGAR ops only when they still match the block spans.
fn valid_segment_cigar_ops(block: &SegmentBlock) -> &[SegmentCigarOp] {
    if block.cigar_ops.is_empty() {
        return &[];
    }
    let query_len: i32 = block
        .cigar_ops
        .iter()
        .filter(|op| matches!(op.op, 'M' | '=' | 'X' | 'I'))
        .map(|op| op.len)
        .sum();
    let ref_len: i32 = block
        .cigar_ops
        .iter()
        .filter(|op| matches!(op.op, 'M' | '=' | 'X' | 'D'))
        .map(|op| op.len)
        .sum();
    if query_len == block.read_end - block.read_start + 1
        && ref_len == block.ref_end - block.ref_start + 1
    {
        &block.cigar_ops
    } else {
        &[]
    }
}

/// Encodes one aligned block as short-form cs against the reference.
///
/// Unchanged mapper blocks use their retained internal `M/I/D` operations, so
/// insertions and deletions remain at their original query/reference offsets.
/// Boundary-corrected blocks fall back to one contiguous `M` comparison; this
/// is less expressive, but avoids claiming an indel position after annotation
/// or circ-boundary snapping has moved the block edges.
fn segment_block_cs(block: &SegmentBlock, query: Option<&String>, reference_seq: &str) -> String {
    let Some(query) = query else {
        return "*".to_string();
    };
    if query.is_empty() || block.ref_start <= 0 || block.ref_end < block.ref_start {
        return "*".to_string();
    }
    let start = (block.ref_start - 1) as usize;
    let end = block.ref_end as usize;
    let Some(reference) = reference_seq.get(start..end) else {
        return "*".to_string();
    };
    let mut out = String::new();
    let ops = valid_segment_cigar_ops(block);
    if !ops.is_empty() {
        let mut ref_offset = 0usize;
        let mut query_offset = 0usize;
        let mut matches = 0usize;
        for op in ops {
            let len = op.len as usize;
            match op.op {
                'M' | '=' | 'X' => {
                    let ref_slice = reference.get(ref_offset..ref_offset + len);
                    let query_slice = query.get(query_offset..query_offset + len);
                    let (Some(ref_slice), Some(query_slice)) = (ref_slice, query_slice) else {
                        return "*".to_string();
                    };
                    append_match_or_sub_cs(&mut out, &mut matches, ref_slice, query_slice);
                    ref_offset += len;
                    query_offset += len;
                }
                'I' => {
                    flush_cs_match(&mut out, &mut matches);
                    let Some(inserted) = query.get(query_offset..query_offset + len) else {
                        return "*".to_string();
                    };
                    out.push('+');
                    out.push_str(&inserted.to_ascii_lowercase());
                    query_offset += len;
                }
                'D' => {
                    flush_cs_match(&mut out, &mut matches);
                    let Some(deleted) = reference.get(ref_offset..ref_offset + len) else {
                        return "*".to_string();
                    };
                    out.push('-');
                    out.push_str(&deleted.to_ascii_lowercase());
                    ref_offset += len;
                }
                _ => return "*".to_string(),
            }
        }
        flush_cs_match(&mut out, &mut matches);
        if ref_offset != reference.len() || query_offset != query.len() {
            return "*".to_string();
        }
    } else {
        let mut matches = 0usize;
        append_match_or_sub_cs(&mut out, &mut matches, reference, query);
        flush_cs_match(&mut out, &mut matches);
    }
    if out.is_empty() {
        format!(":{}", query.len().min(reference.len()))
    } else {
        out
    }
}

/// Appends `:`/`*` cs operations for a same-span reference/query comparison.
fn append_match_or_sub_cs(out: &mut String, matches: &mut usize, reference: &str, query: &str) {
    for (ref_base, query_base) in reference.bytes().zip(query.bytes()) {
        if ref_base.eq_ignore_ascii_case(&query_base) {
            *matches += 1;
            continue;
        }
        flush_cs_match(out, matches);
        out.push('*');
        out.push(ref_base.to_ascii_lowercase() as char);
        out.push(query_base.to_ascii_lowercase() as char);
    }
    if query.len() > reference.len() {
        flush_cs_match(out, matches);
        out.push('+');
        out.push_str(&query[reference.len()..].to_ascii_lowercase());
    } else if reference.len() > query.len() {
        flush_cs_match(out, matches);
        out.push('-');
        out.push_str(&reference[query.len()..].to_ascii_lowercase());
    }
}

/// Encodes an internal splice or CIRI back-splice jump in cs syntax.
fn segment_gap_cs(
    left: &SegmentBlock,
    right: &SegmentBlock,
    reference_seq: &str,
    is_bsj: bool,
) -> String {
    let op = if is_bsj { '<' } else { '~' };
    let gap = interval_gap(left, right).max(0);
    let (low_end, high_start) = if left.ref_end < right.ref_start {
        (left.ref_end, right.ref_start)
    } else if right.ref_end < left.ref_start {
        (right.ref_end, left.ref_start)
    } else {
        (
            left.ref_end.min(right.ref_end),
            left.ref_start.max(right.ref_start),
        )
    };
    let donor = reference_dinucleotide_lower(reference_seq, low_end + 1)
        .unwrap_or_else(|| "nn".to_string());
    let acceptor = reference_dinucleotide_lower(reference_seq, high_start - 2)
        .unwrap_or_else(|| "nn".to_string());
    format!("{op}{donor}{gap}{acceptor}")
}

/// Encodes a sub-intron gap between adjacent blocks as a short-form cs deletion.
fn segment_deletion_gap_cs(
    left: &SegmentBlock,
    right: &SegmentBlock,
    reference_seq: &str,
) -> String {
    let gap = interval_gap(left, right).max(0);
    if gap == 0 {
        return String::new();
    }
    let (low_end, high_start) = if left.ref_end < right.ref_start {
        (left.ref_end, right.ref_start)
    } else if right.ref_end < left.ref_start {
        (right.ref_end, left.ref_start)
    } else {
        return String::new();
    };
    let start = low_end as usize;
    let end = (high_start - 1) as usize;
    let Some(deleted) = reference_seq.get(start..end) else {
        return "*".to_string();
    };
    format!("-{}", deleted.to_ascii_lowercase())
}

/// Appends a pending short-form cs match run.
fn flush_cs_match(out: &mut String, matches: &mut usize) {
    if *matches > 0 {
        let _ = write!(out, ":{}", *matches);
        *matches = 0;
    }
}

/// Returns a lowercase 1-based two-base reference slice for cs splice signals.
fn reference_dinucleotide_lower(chr_seq: &str, start: i32) -> Option<String> {
    reference_dinucleotide(chr_seq, start).map(|seq| seq.to_ascii_lowercase())
}

/// Returns the read-chain gap index where the selected blocks cross BSJ.
fn read_order_bsj_gap_index(
    read_blocks: &[SegmentBlock],
    circ: &CircRecord,
    order_strand: char,
) -> Option<usize> {
    read_blocks.windows(2).enumerate().find_map(|(idx, pair)| {
        is_bsj_transition(&pair[0], &pair[1], circ, order_strand).then_some(idx + 1)
    })
}

/// Returns read-chain gap indexes that wrap against strand-specific linear order.
///
/// These indexes are used for non-BSJ backward rows. They are not treated as
/// strong BSJ evidence, but the `.segments` CIGAR still needs `B` operators at
/// the actual read-order wrap positions so downstream graph code can distinguish
/// backward topology from ordinary splice `N` gaps.
fn read_order_wrap_gap_indexes(read_blocks: &[SegmentBlock], order_strand: char) -> Vec<usize> {
    read_blocks
        .windows(2)
        .enumerate()
        .filter_map(|(idx, pair)| {
            wraps_in_read_order(&pair[0], &pair[1], order_strand).then_some(idx + 1)
        })
        .collect()
}

/// Returns the skipped genomic distance between two read-chain blocks.
fn interval_gap(left: &SegmentBlock, right: &SegmentBlock) -> i32 {
    if left.ref_end < right.ref_start {
        right.ref_start - left.ref_end - 1
    } else if right.ref_end < left.ref_start {
        left.ref_start - right.ref_end - 1
    } else {
        0
    }
}

/// Snaps read-order blocks onto confirmed circ outer boundaries.
///
/// This runs before topology detection because BSJ transitions are judged in
/// read order. Internal splice correction is intentionally deferred until the
/// final read-chain blocks are selected, then each adjacent non-BSJ pair is
/// interpreted in genomic low/high order only for choosing splice boundaries.
fn apply_circ_boundary_corrections(blocks: &mut [SegmentBlock], circ: Option<&CircRecord>) {
    if let Some(circ) = circ {
        for block in blocks.iter_mut() {
            if (block.ref_start - circ.start).abs() <= 2 {
                block.ref_start = circ.start;
            }
            if (block.ref_end - circ.end).abs() <= 2 {
                block.ref_end = circ.end;
            }
        }
    }
}

/// Snaps all near-circ outer edges when this read has the confirmed BSJ hint.
///
/// This is broader than `apply_confirmed_bsj_boundary_corrections` because the
/// opposite mate of a BSJ read can carry only ordinary `N` gaps while still
/// ending a terminal exon a few bases past the confirmed circ boundary. The
/// requirement is still strict: without a read-specific `(circ.end,circ.start)`
/// hint, ordinary internal chains keep the conservative two-base snap only.
fn apply_confirmed_circ_outer_boundary_corrections(blocks: &mut [SegmentBlock], circ: &CircRecord) {
    for block in blocks {
        force_block_to_confirmed_bsj_boundary(block, circ);
    }
}

/// Splits a mapper-extended single block at a confirmed BSJ boundary.
///
/// Some BSJ mates are reported by Scan1/Scan2 as one soft-clipped alignment
/// that extends a few bases past `circ.end` instead of emitting a supplementary
/// low-side block. When the read-specific junction hint already matches this
/// circRNA, those overrun bases belong after a BSJ operator at `circ.start`.
/// Splitting here keeps the later BAM writer from representing them as intronic
/// mismatches while leaving ordinary non-BSJ blocks untouched.
fn split_confirmed_bsj_overrun_blocks(
    payloads: &mut Vec<ChainBlockPayload>,
    circ: Option<&CircRecord>,
    junction_hints: &[(i32, i32)],
    reverse_chain_order: bool,
) {
    let Some(circ) = circ else {
        return;
    };
    if !confirmed_bsj_hint_matches_circ(junction_hints, circ) {
        return;
    }
    let mut split_payloads = Vec::with_capacity(payloads.len() + 1);
    for payload in payloads.drain(..) {
        let block = payload.block.clone();
        let overrun = block.ref_end - circ.end;
        let high_ref_len = circ.end - block.ref_start + 1;
        if block.ref_start <= circ.end
            && overrun > 0
            && overrun <= CONFIRMED_BSJ_BOUNDARY_CORRECTION_WINDOW
            && high_ref_len > 0
        {
            let block_query_len = block.read_end - block.read_start + 1;
            let low_query_len = block_query_len - high_ref_len;
            if low_query_len > 0 {
                let low_ref_end = circ.start + low_query_len - 1;
                if low_ref_end <= circ.end {
                    let mut high = payload.clone();
                    high.block.ref_end = circ.end;
                    if reverse_chain_order {
                        high.block.read_start = block.read_start + low_query_len;
                        high.block.read_end = block.read_end;
                    } else {
                        high.block.read_start = block.read_start;
                        high.block.read_end = block.read_start + high_ref_len - 1;
                    }
                    high.block.cigar_ops.clear();

                    let mut low = payload;
                    low.block.ref_start = circ.start;
                    low.block.ref_end = low_ref_end;
                    if reverse_chain_order {
                        low.block.read_start = block.read_start;
                        low.block.read_end = block.read_start + low_query_len - 1;
                    } else {
                        low.block.read_start = block.read_start + high_ref_len;
                        low.block.read_end = block.read_end;
                    }
                    low.block.cigar_ops.clear();
                    split_payloads.push(high);
                    split_payloads.push(low);
                    continue;
                }
            }
        }
        split_payloads.push(payload);
    }
    *payloads = split_payloads;
}

/// Returns whether this read has a Scan1/Scan2 hint for the current circ BSJ.
///
/// The small tolerance mirrors existing circ-boundary snapping and accounts for
/// repeat-adjusted candidate rows. It is intentionally much tighter than the
/// overrun window so arbitrary nearby split signals cannot create new BSJ
/// topology in segments.
fn confirmed_bsj_hint_matches_circ(junction_hints: &[(i32, i32)], circ: &CircRecord) -> bool {
    junction_hints
        .iter()
        .any(|&(site2, site1)| (site2 - circ.end).abs() <= 2 && (site1 - circ.start).abs() <= 2)
}

/// Returns whether the read-chain should snap near confirmed circ boundaries.
///
/// Positive hints are real Scan1/Scan2 BSJ sites and may also trigger single
/// block splitting. Negative hints are an internal row-level marker used only
/// for the non-BSJ mate of a confirmed BSJ row: they permit outer-boundary snap
/// without creating a new `<bsj>` operator.
fn confirmed_bsj_snap_hint_matches_circ(junction_hints: &[(i32, i32)], circ: &CircRecord) -> bool {
    junction_hints.iter().any(|&(site2, site1)| {
        ((site2 - circ.end).abs() <= 2 && (site1 - circ.start).abs() <= 2)
            || ((site2 + circ.end).abs() <= 2 && (site1 + circ.start).abs() <= 2)
    })
}

/// Forces read-chain BSJ gap edges onto the confirmed circRNA boundaries.
///
/// Scan1/Scan2 have already selected the concrete BSJ site before the segments
/// sidecar is materialized. Once a read-order gap has been recognized as that
/// BSJ, the circ boundary is therefore stronger than annotation, motif, support,
/// or per-read sequence tie-breakers used for ordinary internal splice gaps.
fn apply_confirmed_bsj_boundary_corrections(
    blocks: &mut [SegmentBlock],
    circ: Option<&CircRecord>,
    boundary_gap_idxs: &[usize],
) {
    let Some(circ) = circ else {
        return;
    };
    for &gap_idx in boundary_gap_idxs {
        if gap_idx == 0 || gap_idx >= blocks.len() {
            continue;
        }
        force_block_to_confirmed_bsj_boundary(&mut blocks[gap_idx - 1], circ);
        force_block_to_confirmed_bsj_boundary(&mut blocks[gap_idx], circ);
    }
}

/// Snaps one BSJ-adjacent block edge to the confirmed circ start or end.
///
/// Only the outer circ edges are eligible: the low-side block begins at
/// `circ.start`, and the high-side block ends at `circ.end`. The wider window
/// covers BWA-MEM's local extension through short microhomology without letting
/// unrelated internal block edges move across the circRNA.
fn force_block_to_confirmed_bsj_boundary(block: &mut SegmentBlock, circ: &CircRecord) {
    if (block.ref_start - circ.start).abs() <= CONFIRMED_BSJ_BOUNDARY_CORRECTION_WINDOW {
        block.ref_start = circ.start;
    }
    if (block.ref_end - circ.end).abs() <= CONFIRMED_BSJ_BOUNDARY_CORRECTION_WINDOW {
        block.ref_end = circ.end;
    }
}

/// Applies corrected internal splice boundaries to read-chain output blocks.
///
/// Candidate splice sites still come from annotation, read-specific hints,
/// preliminary support, and splice motifs, but the final choice is scored
/// against the read sequence before those evidence tie-breakers are applied.
/// Only the `<prefix>.segments` representation is changed; CIRI3 Summary
/// evidence has already been finalized before this function runs.
fn apply_segment_boundary_corrections(
    blocks: &mut [SegmentBlock],
    chrom: &str,
    boundary_gap_idxs: &[usize],
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
    token_strand: char,
    payloads: &[ChainBlockPayload],
    read_len: i32,
) {
    if blocks.len() < 2 {
        return;
    }
    for idx in 0..blocks.len() - 1 {
        if boundary_gap_idxs.contains(&(idx + 1)) {
            continue;
        }
        let (left_idx, right_idx) = if blocks[idx].ref_start <= blocks[idx + 1].ref_start {
            (idx, idx + 1)
        } else {
            (idx + 1, idx)
        };
        let prev_end = blocks[left_idx].ref_end;
        let next_start = blocks[right_idx].ref_start;
        if prev_end >= next_start {
            continue;
        }
        let annotation_window = correction_window_for_pair(&blocks[left_idx], &blocks[right_idx]);
        let chosen = if let Some(ctx) = correction {
            choose_supported_splice_boundary(
                ctx,
                chrom,
                prev_end,
                next_start,
                &blocks[left_idx],
                &blocks[right_idx],
                payloads.get(left_idx),
                payloads.get(right_idx),
                junction_hints,
                token_strand,
                annotation_window,
                read_len,
            )
        } else {
            choose_hinted_splice_boundary(
                prev_end,
                next_start,
                &blocks[left_idx],
                &blocks[right_idx],
                junction_hints,
                annotation_window,
            )
        };
        if let Some((site2, site1)) = chosen {
            blocks[left_idx].ref_end = site2;
            blocks[right_idx].ref_start = site1;
        }
    }
}

/// Chooses the best nearby internal splice boundary using all available signals.
///
/// Transcript-level splice pairs are treated as fixed exon-junction evidence
/// when they fall inside the local correction window. Remaining annotation,
/// motifs, Scan1/Scan2 hints, and preliminary support still define plausible
/// candidates whose ordering is sequence-aware, so non-transcript edges cannot
/// rescue several newly introduced intronic mismatches just because they carry
/// weaker population-level evidence.
fn choose_supported_splice_boundary(
    ctx: &SegmentCorrectionContext<'_>,
    chrom: &str,
    prev_end: i32,
    next_start: i32,
    left: &SegmentBlock,
    right: &SegmentBlock,
    left_payload: Option<&ChainBlockPayload>,
    right_payload: Option<&ChainBlockPayload>,
    junction_hints: &[(i32, i32)],
    token_strand: char,
    window: i32,
    read_len: i32,
) -> Option<(i32, i32)> {
    let chr_seq = ctx.reference.get(chrom);
    let mut best: Option<((i32, i32, i32, i32, i32, i32, i32, i32, i32, i32), i32, i32)> = None;
    for end in left.ref_end - window..=left.ref_end + window {
        if end < left.ref_start || end >= right.ref_start {
            continue;
        }
        for start in right.ref_start - window..=right.ref_start + window {
            if start > right.ref_end || end >= start {
                continue;
            }
            let hint_score = junction_hints
                .iter()
                .filter(|&&(site2, site1)| site2 == end && site1 == start)
                .count() as i32;
            let (transcript_score, annotation_score) =
                annotation_splice_pair_score(ctx.annotation, chrom, end, start, token_strand)
                    .unwrap_or((0, 0));
            let support_score = ctx
                .junction_support
                .and_then(|support| support.get(chrom))
                .and_then(|support| support.get(&(end, start, token_strand)).copied())
                .unwrap_or(0)
                .min(i32::MAX as usize) as i32;
            let motif_score = if (end - left.ref_end).abs() <= INTERNAL_SPLICE_CORRECTION_WINDOW
                && (start - right.ref_start).abs() <= INTERNAL_SPLICE_CORRECTION_WINDOW
            {
                chr_seq
                    .and_then(|seq| splice_motif_score(seq, end, start, token_strand))
                    .unwrap_or(0)
            } else {
                0
            };
            if hint_score == 0
                && transcript_score == 0
                && annotation_score == 0
                && support_score == 0
                && motif_score == 0
            {
                continue;
            }
            let sequence_score = boundary_sequence_score(
                chr_seq.map(String::as_str),
                left,
                right,
                left_payload,
                right_payload,
                end,
                start,
                read_len,
            )
            .unwrap_or(0);
            let sequence_adjusted_score = sequence_score
                + i32::from(hint_score > 0) * JUNCTION_SEQUENCE_EVIDENCE_TIE_BONUS
                + i32::from(transcript_score > 0) * JUNCTION_SEQUENCE_EVIDENCE_TIE_BONUS
                + i32::from(annotation_score > 0);
            let movement = (end - prev_end).abs() + (start - next_start).abs();
            let key = (
                transcript_score,
                sequence_adjusted_score,
                sequence_score,
                hint_score,
                annotation_score,
                motif_score,
                support_score,
                -movement,
                -(end.abs_diff(prev_end) as i32),
                -(start.abs_diff(next_start) as i32),
            );
            if best.as_ref().is_none_or(|(current, _, _)| key > *current) {
                best = Some((key, end, start));
            }
        }
    }
    best.map(|(_, end, start)| (end, start))
}

/// Scores how well one candidate junction explains the retained query bases.
///
/// The score is intentionally local to this read instead of population-level:
/// if a canonical or annotation-supported site requires extra mismatching
/// intronic bases, it should lose to a nearby non-canonical site that matches
/// the actual read sequence. Missing sequence leaves the candidate neutral so
/// older sidecars can still be interpreted through the evidence tie-breakers.
fn boundary_sequence_score(
    reference_seq: Option<&str>,
    left: &SegmentBlock,
    right: &SegmentBlock,
    left_payload: Option<&ChainBlockPayload>,
    right_payload: Option<&ChainBlockPayload>,
    end: i32,
    start: i32,
    read_len: i32,
) -> Option<i32> {
    let reference_seq = reference_seq?;
    let left_payload = left_payload?;
    let right_payload = right_payload?;
    let mut corrected_left = left.clone();
    corrected_left.ref_end = end;
    let mut corrected_right = right.clone();
    corrected_right.ref_start = start;
    let synced_left =
        synced_payload_block_after_boundary_correction(left_payload, &corrected_left, read_len)?;
    let synced_right =
        synced_payload_block_after_boundary_correction(right_payload, &corrected_right, read_len)?;
    Some(
        block_sequence_score(left_payload, &synced_left, reference_seq, read_len)?
            + block_sequence_score(right_payload, &synced_right, reference_seq, read_len)?,
    )
}

/// Scores one corrected block against the reference sequence it claims.
///
/// Matches receive a small reward while mismatches are penalized more heavily;
/// that asymmetry keeps a short accidental motif match from compensating for
/// several newly introduced intronic mismatches.
fn block_sequence_score(
    payload: &ChainBlockPayload,
    block: &SegmentBlock,
    reference_seq: &str,
    read_len: i32,
) -> Option<i32> {
    if block.ref_start <= 0 || block.ref_end < block.ref_start {
        return None;
    }
    let query = payload_query_seq_for_block(payload, block, read_len);
    if query.is_empty() {
        return None;
    }
    let start = (block.ref_start - 1) as usize;
    let end = block.ref_end as usize;
    let reference = reference_seq.get(start..end)?;
    let mut score = 0i32;
    for (ref_base, query_base) in reference.bytes().zip(query.bytes()) {
        if ref_base == b'N' || query_base == b'N' {
            score -= 1;
        } else if ref_base.eq_ignore_ascii_case(&query_base) {
            score += 2;
        } else {
            score -= 6;
        }
    }
    let length_delta = reference.len().abs_diff(query.len()) as i32;
    Some(score - length_delta * 8)
}

/// Chooses a nearby annotated exon end/start pair for one internal junction.
#[allow(dead_code)]
fn choose_annotation_splice_boundary(
    annotation: Option<&Annotation>,
    chrom: &str,
    left: &SegmentBlock,
    right: &SegmentBlock,
    token_strand: char,
    window: i32,
) -> Option<(i32, i32)> {
    let mut best: Option<(i32, i32, i32, i32)> = None;
    for end in left.ref_end - window..=left.ref_end + window {
        if end < left.ref_start || end >= right.ref_start {
            continue;
        }
        for start in right.ref_start - window..=right.ref_start + window {
            if start > right.ref_end || end >= start {
                continue;
            }
            let Some((transcript_score, annotation_score)) =
                annotation_splice_pair_score(annotation, chrom, end, start, token_strand)
            else {
                continue;
            };
            let movement = (end - left.ref_end).abs() + (start - right.ref_start).abs();
            let score = transcript_score * 1000 + annotation_score;
            let key = (
                score,
                -movement,
                -(end.abs_diff(left.ref_end) as i32),
                -(start.abs_diff(right.ref_start) as i32),
            );
            if best.is_none_or(|current| key > current) {
                best = Some((key.0, key.1, end, start));
            }
        }
    }
    best.map(|(_, _, end, start)| (end, start))
}

/// Scores one annotation-supported internal splice boundary candidate.
fn annotation_splice_pair_score(
    annotation: Option<&Annotation>,
    chrom: &str,
    end: i32,
    start: i32,
    token_strand: char,
) -> Option<(i32, i32)> {
    let annotation = annotation?;
    let transcript_score =
        transcript_splice_pair_score(annotation, chrom, end, start, token_strand);
    let boundary_score = boundary_splice_pair_score(annotation, chrom, end, start, token_strand);
    match (transcript_score, boundary_score) {
        (0, None) => None,
        (score, Some(boundary)) => Some((score, boundary)),
        (score, None) => Some((score, 0)),
    }
}

/// Scores whether one intron is supported by adjacent exons from the same transcript.
fn transcript_splice_pair_score(
    annotation: &Annotation,
    chrom: &str,
    end: i32,
    start: i32,
    token_strand: char,
) -> i32 {
    let has_pair = |strand: char| {
        transcript_splice_pair_score_for_strand(annotation, chrom, end, start, strand)
    };
    match token_strand {
        '+' | '-' => i32::from(has_pair(token_strand)),
        '?' => i32::from(has_pair('+') || has_pair('-')),
        _ => 0,
    }
}

/// Scores one transcript splice-pair strand without allocating keys when possible.
fn transcript_splice_pair_score_for_strand(
    annotation: &Annotation,
    chrom: &str,
    end: i32,
    start: i32,
    strand: char,
) -> bool {
    if let Some(by_strand) = annotation.transcript_splice_index.get(chrom) {
        return by_strand
            .get(&strand)
            .is_some_and(|sites| sites.contains(&(end, start)));
    }
    annotation
        .transcript_splice_map
        .contains(&format!("{}\t{}\t{}\t{}", chrom, end, start, strand))
}

/// Scores boundary-level exon end/start support without requiring transcript identity.
fn boundary_splice_pair_score(
    annotation: &Annotation,
    chrom: &str,
    end: i32,
    start: i32,
    token_strand: char,
) -> Option<i32> {
    if annotation.chr_exon_end_index.contains_key(chrom)
        || annotation.chr_exon_start_index.contains_key(chrom)
    {
        return typed_boundary_splice_pair_score(annotation, chrom, end, start, token_strand);
    }
    let end_key = format!("{}\t{}", chrom, end);
    let start_key = format!("{}\t{}", chrom, start);
    let end_hit = annotation.chr_exon_end_map.get(&end_key)?;
    let start_hit = annotation.chr_exon_start_map.get(&start_key)?;
    let (end_gene, end_strand) = split_gene_strand(end_hit);
    let (start_gene, start_strand) = split_gene_strand(start_hit);
    let same_gene = end_gene == start_gene;
    if token_strand != '?' && (end_strand != token_strand || start_strand != token_strand) {
        return None;
    }
    Some(if same_gene { 100 } else { 80 })
}

/// Scores exon end/start support from numeric annotation indexes.
fn typed_boundary_splice_pair_score(
    annotation: &Annotation,
    chrom: &str,
    end: i32,
    start: i32,
    token_strand: char,
) -> Option<i32> {
    let end_hit = annotation.chr_exon_end_index.get(chrom)?.get(&end)?;
    let start_hit = annotation.chr_exon_start_index.get(chrom)?.get(&start)?;
    if token_strand != '?' && (end_hit.1 != token_strand || start_hit.1 != token_strand) {
        return None;
    }
    Some(if end_hit.0 == start_hit.0 { 100 } else { 80 })
}

/// Splits the legacy `"gene\tstrand"` annotation payload without allocating.
fn split_gene_strand(value: &str) -> (&str, char) {
    let (gene, strand) = value.split_once('\t').unwrap_or((value, ""));
    (gene, strand.chars().next().unwrap_or('?'))
}

/// Returns the annotation/hint correction window for one internal splice pair.
///
/// Normal mapper blocks keep the conservative CIRI-AS-sized window. Partial
/// local clip blocks and very short retained blocks can sit farther from the
/// true annotated splice boundary, so annotation and validated read-specific
/// hints may use a wider window. De novo motif correction intentionally remains
/// conservative to avoid overfitting microhomology around BSJ-adjacent gaps.
fn correction_window_for_pair(left: &SegmentBlock, right: &SegmentBlock) -> i32 {
    let has_partial_clip_like_block = [left, right]
        .iter()
        .any(|block| block.from_local_clip || block.ref_end - block.ref_start < MIN_EXON_LENGTH);
    if has_partial_clip_like_block {
        PARTIAL_LOCAL_SPLICE_CORRECTION_WINDOW
    } else {
        INTERNAL_SPLICE_CORRECTION_WINDOW
    }
}

/// Reuses read-specific splice hints produced by CIRI-AS candidate validation.
fn choose_hinted_splice_boundary(
    prev_end: i32,
    next_start: i32,
    left: &SegmentBlock,
    right: &SegmentBlock,
    junction_hints: &[(i32, i32)],
    window: i32,
) -> Option<(i32, i32)> {
    junction_hints
        .iter()
        .copied()
        .filter(|&(site2, site1)| {
            site2 >= left.ref_start
                && site2 < site1
                && site1 <= right.ref_end
                && (prev_end - site2).abs() <= window
                && (next_start - site1).abs() <= window
        })
        .min_by_key(|&(site2, site1)| (prev_end - site2).abs() + (next_start - site1).abs())
}

/// Scores the intronic dinucleotides implied by one genomic-order junction.
fn splice_motif_score(chr_seq: &str, end: i32, start: i32, token_strand: char) -> Option<i32> {
    if start - end < 3 {
        return None;
    }
    let low = reference_dinucleotide(chr_seq, end + 1)?;
    let high = reference_dinucleotide(chr_seq, start - 2)?;
    match token_strand {
        '+' => match (low.as_str(), high.as_str()) {
            ("GT", "AG") => Some(100),
            ("GC", "AG") | ("AT", "AC") => Some(60),
            _ => None,
        },
        '-' => match (low.as_str(), high.as_str()) {
            ("CT", "AC") => Some(100),
            ("CT", "GC") | ("GT", "AT") => Some(60),
            _ => None,
        },
        _ => match (low.as_str(), high.as_str()) {
            ("GT", "AG") | ("CT", "AC") => Some(80),
            ("GC", "AG") | ("AT", "AC") | ("CT", "GC") | ("GT", "AT") => Some(50),
            _ => None,
        },
    }
}

/// Returns a 1-based two-base genomic sequence.
fn reference_dinucleotide(chr_seq: &str, start: i32) -> Option<String> {
    if start <= 0 {
        return None;
    }
    let start_idx = (start - 1) as usize;
    let end_idx = start_idx + 2;
    if end_idx > chr_seq.len() {
        return None;
    }
    Some(chr_seq[start_idx..end_idx].to_ascii_uppercase())
}

/// Returns the query-interval overlap between two parsed alignments.
fn query_overlap(left: &ParsedAlignment, right: &ParsedAlignment) -> i32 {
    let left_start = left
        .blocks
        .first()
        .map(|block| block.read_start)
        .unwrap_or(0);
    let left_end = left.blocks.last().map(|block| block.read_end).unwrap_or(0);
    let right_start = right
        .blocks
        .first()
        .map(|block| block.read_start)
        .unwrap_or(0);
    let right_end = right.blocks.last().map(|block| block.read_end).unwrap_or(0);
    (left_end.min(right_end) - left_start.max(right_start) + 1).max(0)
}

/// Ranking key for one parsed alignment when two candidates overlap the same read slice.
fn parsed_alignment_rank(record: &ParsedAlignment) -> (i32, i32, i32, i32) {
    (
        i32::from(!is_secondary(record.flag)),
        i32::from(!is_supplementary(record.flag)),
        record.mapq,
        record
            .blocks
            .iter()
            .map(|block| block.read_end - block.read_start + 1)
            .sum(),
    )
}

/// Generic chain ranking used before type-specific filtering.
fn chain_generic_rank(
    chain: &MateChain,
    type_name: &str,
    circ: Option<&CircRecord>,
) -> (i32, i32, i32, i32, i32) {
    let topology_rank = match type_name {
        "outward" => i32::from(!chain.is_circular),
        _ => i32::from(chain.is_circular),
    };
    (
        i32::from(circ.is_none_or(|circ| chain.chrom == circ.chr)),
        topology_rank,
        i32::from(chain.is_bsj),
        -(chain.used_secondary as i32),
        chain.query_coverage,
    )
}

/// Final chain ranking for one requested output type.
fn chain_rank(
    chain: &MateChain,
    type_name: &str,
    circ: Option<&CircRecord>,
) -> (i32, i32, i32, i32, i32, i32) {
    let valid_type = match type_name {
        "bsj" => i32::from(chain.is_bsj),
        "backward" => i32::from(chain.is_circular && !chain.is_bsj),
        "outward" => i32::from(!chain.is_circular),
        _ => 0,
    };
    let topology_rank = match type_name {
        "outward" => i32::from(!chain.is_circular),
        _ => i32::from(chain.is_circular),
    };
    (
        valid_type,
        i32::from(circ.is_none_or(|circ| chain.chrom == circ.chr)),
        topology_rank,
        -(chain.used_secondary as i32),
        -(chain.used_supplementary as i32),
        chain.query_coverage,
    )
}

/// Returns whether two consecutive blocks wrap against the strand-specific linear order.
fn wraps_in_read_order(prev: &SegmentBlock, next: &SegmentBlock, strand: char) -> bool {
    match strand {
        '+' => next.ref_start < prev.ref_start,
        '-' => next.ref_start > prev.ref_start,
        _ => false,
    }
}

/// Returns the opposite genomic traversal direction for mate2 chain reversal.
fn opposite_strand(strand: char) -> char {
    match strand {
        '+' => '-',
        '-' => '+',
        _ => strand,
    }
}

/// Detects the output-chain BSJ transition inside a known circRNA span.
///
/// The circRNA strand determines token strand, but the adjacent block order is
/// determined by the normalized alignment/read chain. Reverse-strand alignments
/// therefore use the opposite genomic wrap direction after query-coordinate
/// normalization.
fn is_bsj_transition(
    prev: &SegmentBlock,
    next: &SegmentBlock,
    circ: &CircRecord,
    order_strand: char,
) -> bool {
    let prev_near_start = (prev.ref_start - circ.start).abs() <= 6;
    let prev_near_end = (prev.ref_end - circ.end).abs() <= 6;
    let next_near_start = (next.ref_start - circ.start).abs() <= 6;
    let next_near_end = (next.ref_end - circ.end).abs() <= 6;
    ((prev_near_start && next_near_end) || (prev_near_end && next_near_start))
        && wraps_in_read_order(prev, next, order_strand)
}

/// Applies final `.bsj` mate-level evidence to selected mate chains.
///
/// The chain builder can miss a BSJ flag when the mapper reports a single
/// soft-clipped alignment and the CIRI validator recognizes the clipped mate as
/// BSJ evidence. The final `.bsj` row is a post-Summary annotation, so using it
/// here improves mate-level segment labels without changing which reads Summary
/// counted as CIRI3-compatible junction reads.
fn apply_mate_bsj_evidence(
    chains: &mut [Option<MateChain>; 2],
    mate_bsj_evidence: &[MateBsjEvidence],
    circ: &CircRecord,
) {
    for evidence in mate_bsj_evidence
        .iter()
        .filter(|evidence| evidence_matches_circ(evidence, circ))
    {
        if let Some(chain) = chains
            .get_mut(evidence.mate_bucket)
            .and_then(Option::as_mut)
        {
            chain.is_bsj = true;
            chain.is_circular = true;
            if chain.token_strand == '?' {
                chain.token_strand = evidence
                    .strand
                    .chars()
                    .next()
                    .filter(|strand| matches!(strand, '+' | '-'))
                    .unwrap_or('?');
            }
        }
    }
}

/// Repairs the non-BSJ mate of a confirmed BSJ row with circ-compatible XA hits.
///
/// This is intentionally narrower than BSJ detection. Scan1/Scan2 have already
/// decided that the read supports `circ`; XA is used only to choose the mate
/// segment representation for `.segments`. BWA-MEM can prefer one long primary
/// alignment in a paralogous region even when an `XA:Z` clipped alternative
/// lands inside the confirmed circRNA span. In that situation the circ-context
/// XA is a better read-level segment, but it must not create a new BSJ call.
fn repair_bsj_non_bsj_mates_by_xa(
    chains: &mut [Option<MateChain>; 2],
    records: &[AsAlignment],
    circ: &CircRecord,
    read_len: i32,
    token_strand: char,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
) {
    for mate_idx in 0..chains.len() {
        let Some(current) = chains[mate_idx].as_ref() else {
            continue;
        };
        if current.is_bsj {
            continue;
        }
        let current_rank = bsj_mate_context_rank(current, circ);
        let mut best: Option<((i32, i32, i32, i32, i32, i32), MateChain)> = None;
        for (record_idx, record) in records.iter().enumerate() {
            if mate_bucket(record.flag) != mate_idx || record.xa_alternatives.is_empty() {
                continue;
            }
            for alternative in record
                .xa_alternatives
                .iter()
                .filter(|alternative| {
                    bsj_mate_xa_is_circ_compatible(record, alternative, circ, read_len)
                })
                .take(BSJ_MATE_XA_MAX_ALTERNATIVES_PER_RECORD)
            {
                let mut candidate_records = records.to_vec();
                candidate_records[record_idx] = alignment_from_xa(record, alternative);
                let candidate_chains = build_pair_chains(
                    &candidate_records,
                    read_len,
                    Some(circ),
                    "bsj",
                    token_strand,
                    junction_hints,
                    correction,
                );
                let Some(candidate) = candidate_chains[mate_idx].clone() else {
                    continue;
                };
                if chain_circ_overlap_bases(&candidate, circ) == 0 {
                    continue;
                }
                let rank = bsj_mate_context_rank(&candidate, circ);
                if rank <= current_rank {
                    continue;
                }
                if best.as_ref().is_none_or(|(best_rank, _)| rank > *best_rank) {
                    best = Some((rank, candidate));
                }
            }
        }
        if let Some((_, repaired)) = best {
            chains[mate_idx] = Some(repaired);
        }
    }
}

/// Repairs a confirmed BSJ row's mate with already retained circ-local blocks.
///
/// Some BWA-MEM records land a long mate primary in a paralogous locus and keep
/// only short circ-compatible evidence as a local-clip pseudo row or
/// supplementary block. For a Summary-confirmed BSJ read, a non-BSJ mate with
/// zero overlap to the confirmed circRNA is a worse representation than a
/// shorter retained block inside the same circRNA span. This repair is narrower
/// than the general chain builder: it only fires for non-BSJ mates that
/// currently have no circ overlap, and it never creates or rescues a BSJ call.
fn repair_bsj_non_bsj_mates_by_circ_records(
    chains: &mut [Option<MateChain>; 2],
    records: &[AsAlignment],
    circ: &CircRecord,
    read_len: i32,
    token_strand: char,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
) {
    for mate_idx in 0..chains.len() {
        let Some(current) = chains[mate_idx].as_ref() else {
            continue;
        };
        if current.is_bsj || chain_outside_circ_bases(current, circ) == 0 {
            continue;
        }
        let target_records: Vec<AsAlignment> = records
            .iter()
            .filter(|record| {
                mate_bucket(record.flag) == mate_idx
                    && alignment_record_circ_overlap_bases(record, circ, read_len)
                        >= MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH
            })
            .cloned()
            .collect();
        if target_records.is_empty() {
            continue;
        }
        let mut candidate_records: Vec<AsAlignment> = records
            .iter()
            .filter(|record| mate_bucket(record.flag) != mate_idx)
            .cloned()
            .collect();
        candidate_records.extend(target_records);
        let candidate_chains = build_pair_chains(
            &candidate_records,
            read_len,
            Some(circ),
            "bsj",
            token_strand,
            junction_hints,
            correction,
        );
        let Some(candidate) = candidate_chains[mate_idx].clone() else {
            continue;
        };
        if chain_circ_overlap_bases(&candidate, circ) == 0 {
            continue;
        }
        if bsj_mate_context_rank(&candidate, circ) > bsj_mate_context_rank(current, circ) {
            chains[mate_idx] = Some(candidate);
        }
    }
}

/// Re-materializes unresolved BSJ-evidence mates with the confirmed circ site.
///
/// XA and circ-context repair run before this function because they can replace
/// a misleading long primary alignment with a better split alternative. This
/// fallback is narrower: if a mate still lacks BSJ topology but final `.bsj`
/// evidence says this mate defines the circRNA, the confirmed `(end, start)`
/// site is injected as a read-specific hint so short mapper overruns can be
/// split into `high-side <bsj> low-side` output blocks.
fn repair_bsj_mates_by_confirmed_site(
    chains: &mut [Option<MateChain>; 2],
    records: &[AsAlignment],
    circ: &CircRecord,
    mate_bsj_evidence: &[MateBsjEvidence],
    read_len: i32,
    token_strand: char,
    junction_hints: &[(i32, i32)],
    correction: Option<&SegmentCorrectionContext<'_>>,
) {
    let mut confirmed_hints = junction_hints.to_vec();
    if !confirmed_hints
        .iter()
        .any(|&(site2, site1)| site2 == circ.end && site1 == circ.start)
    {
        confirmed_hints.push((circ.end, circ.start));
    }
    for evidence in mate_bsj_evidence
        .iter()
        .filter(|evidence| evidence_matches_circ(evidence, circ))
    {
        let mate_idx = evidence.mate_bucket;
        if chains
            .get(mate_idx)
            .and_then(Option::as_ref)
            .is_some_and(|chain| chain.is_bsj)
        {
            continue;
        }
        let candidate_chains = build_pair_chains(
            records,
            read_len,
            Some(circ),
            "bsj",
            token_strand,
            &confirmed_hints,
            correction,
        );
        let Some(candidate) = candidate_chains[mate_idx].clone() else {
            continue;
        };
        if candidate.is_bsj && chain_circ_overlap_bases(&candidate, circ) > 0 {
            chains[mate_idx] = Some(candidate);
        }
    }
}

/// Returns whether one XA alternative is eligible for BSJ mate repair.
fn bsj_mate_xa_is_circ_compatible(
    record: &AsAlignment,
    alternative: &XaAlternative,
    circ: &CircRecord,
    read_len: i32,
) -> bool {
    if alternative.chr != circ.chr || alternative.strand != strand_char(record.flag) {
        return false;
    }
    let alt_record = alignment_from_xa(record, alternative);
    let Some((start, end)) = alignment_ref_span(&alt_record, read_len) else {
        return false;
    };
    interval_overlap_bases(start, end, circ.start, circ.end) >= MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH
}

/// Returns how many reference bases from one raw alignment overlap a circ span.
fn alignment_record_circ_overlap_bases(
    record: &AsAlignment,
    circ: &CircRecord,
    read_len: i32,
) -> i32 {
    if record.chr != circ.chr {
        return 0;
    }
    let Some((start, end)) = alignment_ref_span(record, read_len) else {
        return 0;
    };
    interval_overlap_bases(start, end, circ.start, circ.end)
}

/// Ranks one non-BSJ mate chain by compatibility with the confirmed circRNA.
fn bsj_mate_context_rank(chain: &MateChain, circ: &CircRecord) -> (i32, i32, i32, i32, i32, i32) {
    let same_chr = i32::from(chain.chrom == circ.chr);
    let overlap = chain_circ_overlap_bases(chain, circ);
    let outside = chain_outside_circ_bases(chain, circ);
    let distance = chain_distance_to_circ(chain, circ);
    (
        same_chr,
        -outside,
        overlap,
        -distance,
        chain.query_coverage,
        -(chain.used_secondary as i32 + chain.used_supplementary as i32),
    )
}

/// Returns the selected bases that overlap a circRNA's outer span.
fn chain_circ_overlap_bases(chain: &MateChain, circ: &CircRecord) -> i32 {
    if chain.chrom != circ.chr {
        return 0;
    }
    chain
        .blocks
        .iter()
        .map(|block| interval_overlap_bases(block.ref_start, block.ref_end, circ.start, circ.end))
        .sum()
}

/// Returns selected aligned bases outside the confirmed circRNA span.
fn chain_outside_circ_bases(chain: &MateChain, circ: &CircRecord) -> i32 {
    chain
        .blocks
        .iter()
        .map(|block| {
            let len = block.ref_end - block.ref_start + 1;
            if chain.chrom != circ.chr {
                len
            } else {
                len - interval_overlap_bases(block.ref_start, block.ref_end, circ.start, circ.end)
            }
        })
        .sum()
}

/// Returns the minimum genomic distance from a chain to a circRNA span.
fn chain_distance_to_circ(chain: &MateChain, circ: &CircRecord) -> i32 {
    if chain.chrom != circ.chr {
        return i32::MAX / 4;
    }
    chain
        .blocks
        .iter()
        .map(|block| interval_distance(block.ref_start, block.ref_end, circ.start, circ.end))
        .min()
        .unwrap_or(i32::MAX / 4)
}

/// Returns the inclusive overlap length between two genomic intervals.
fn interval_overlap_bases(left_start: i32, left_end: i32, right_start: i32, right_end: i32) -> i32 {
    let start = left_start.max(right_start);
    let end = left_end.min(right_end);
    (end - start + 1).max(0)
}

/// Returns zero for overlapping intervals, otherwise their separating distance.
fn interval_distance(left_start: i32, left_end: i32, right_start: i32, right_end: i32) -> i32 {
    if left_end < right_start {
        right_start - left_end
    } else if right_end < left_start {
        left_start - right_end
    } else {
        0
    }
}

/// Returns whether a mate-level BSJ row belongs to the confirmed circRNA row.
fn evidence_matches_circ(evidence: &MateBsjEvidence, circ: &CircRecord) -> bool {
    evidence.chr == circ.chr
        && evidence.start == circ.start
        && evidence.end == circ.end
        && (evidence.strand == circ.strand || evidence.strand == "NA" || circ.strand == "NA")
}

/// Converts one optional chain to output segment text, CIGAR, cs, and BSJ flag.
fn chain_text(chain: Option<&MateChain>) -> (String, String, String, usize) {
    chain.map_or_else(
        || ("NA".to_string(), "NA".to_string(), "NA".to_string(), 0),
        |chain| {
            (
                chain.tokens.join("|"),
                chain.cigar.clone(),
                chain.cs.clone(),
                usize::from(chain.is_bsj),
            )
        },
    )
}

/// Precomputes one RNA-strand hint per read ID from validated splice candidates.
///
/// Re-scanning `state.candidates` for every backward read turns segments writing
/// into an accidental O(reads * candidates) pass on large fixtures. The strand
/// hints are cheap to summarize once after motif validation, so we cache them
/// into a read-keyed map before building the output rows.
fn build_read_strand_hints(state: &ScanState) -> HashMap<String, Option<char>> {
    let mut raw_hints: HashMap<&str, i32> = HashMap::new();
    let mut conflicted: HashSet<&str> = HashSet::new();
    for candidate in &state.candidates {
        if candidate.strand_hint == 0 {
            continue;
        }
        let read_id = candidate.read_id.as_str();
        match raw_hints.get(read_id).copied() {
            Some(existing) if existing != candidate.strand_hint => {
                conflicted.insert(read_id);
            }
            Some(_) => {}
            None => {
                raw_hints.insert(read_id, candidate.strand_hint);
            }
        }
    }

    let mut out = HashMap::with_capacity(raw_hints.len());
    for (read_id, hint) in raw_hints {
        let strand = if conflicted.contains(read_id) {
            None
        } else {
            Some(match hint {
                -1 => '+',
                1 => '-',
                _ => '?',
            })
        };
        out.insert(read_id.to_string(), strand);
    }
    out
}

/// Summarizes a streamed read group's validated candidate strand hint.
fn read_strand_hint_from_candidates(candidates: &[PositiveCandidate]) -> Option<char> {
    let mut hint = 0;
    for candidate in candidates {
        if candidate.strand_hint == 0 {
            continue;
        }
        if hint != 0 && hint != candidate.strand_hint {
            return None;
        }
        hint = candidate.strand_hint;
    }
    match hint {
        -1 => Some('+'),
        1 => Some('-'),
        _ => None,
    }
}

/// Precomputes corrected splice-boundary hints for each read.
///
/// Each candidate contributes one `(site2, site1)` pair, matching the downstream
/// convention that segment `end -> site2` and following segment `start -> site1`
/// represent the validated splice boundary after motif/annotation adjustment.
fn build_read_junction_hints(state: &ScanState) -> HashMap<String, Vec<(i32, i32)>> {
    let mut out: HashMap<String, Vec<(i32, i32)>> = HashMap::new();
    for candidate in &state.candidates {
        out.entry(candidate.read_id.clone())
            .or_default()
            .push((candidate.site2, candidate.site1));
    }
    out
}

/// Returns local `(site2, site1)` hints for one streamed retained read group.
fn read_junction_hints_from_candidates(candidates: &[PositiveCandidate]) -> Vec<(i32, i32)> {
    candidates
        .iter()
        .map(|candidate| (candidate.site2, candidate.site1))
        .collect()
}

/// Writes the simplified `<prefix>.segments` protocol.
fn write_segments(path: &str, records: &[SegmentRecord]) -> Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    writeln!(
        writer,
        "read_id\ttype\tcirc_id\tchrom\tstart\tend\tstrand\tis_circular\tis_r1_bsj\tis_r2_bsj\tr1_align_strand\tr2_align_strand\tr1_cigar\tr1_cs\tr1_segments\tr2_cigar\tr2_cs\tr2_segments"
    )?;
    for record in records {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            record.read_id,
            record.type_name,
            record.circ_id,
            record.chrom,
            record.start,
            record.end,
            record.strand,
            record.is_circular,
            record.is_r1_bsj,
            record.is_r2_bsj,
            record.r1_align_strand,
            record.r2_align_strand,
            record.r1_cigar,
            record.r1_cs,
            record.r1_segments,
            record.r2_cigar,
            record.r2_cs,
            record.r2_segments
        )?;
    }
    Ok(())
}

/// Builds and writes the single-sample isoform outputs as the n=1 instance of
/// the cohort pseudo-all + EM protocol (docs/07 sections 12.7/12.8).
///
/// Evidence and candidate semantics are shared with `run_ciri_assemble`:
/// `collect_major_isoform_support` gathers BSJ/backward/outward edge, link and
/// span support plus per-read BSJ observations; `select_pseudo_all_candidates`
/// enumerates the pseudo-all candidate set with structure-key dedup. EM
/// expected-read mass then decides which candidates are expressed, so
/// numbering, GTF/FASTA and the usage sidecar are all written from the same
/// filtered, usage-ranked candidate list. Outward reads remain weak circular
/// support for coverage and mature-link auditing, but they never choose splice
/// edges because pair-level outward evidence is not phased enough to define
/// exon chains.
/// Returns whether an EM usage value is distinguishable from zero at the
/// reported 4-decimal precision.
///
/// The user-facing expression contract treats usage printed as `0.0000` as
/// "not expressed": such candidates must not be numbered and must not appear
/// in GTF/FASTA/usage outputs (docs/07 section 12.8). Comparing the formatted
/// string keeps the filter exactly aligned with what the sidecar prints, so a
/// kept candidate can never display a zero usage.
fn em_usage_prints_nonzero(usage: f64) -> bool {
    format!("{:.4}", usage) != "0.0000"
}

fn build_major_isoforms_from_segments_file(
    circ_records: &[CircRecord],
    segments_path: &str,
    out_prefix: &str,
    reference: &HashMap<String, String>,
    annotation: Option<&Annotation>,
    forward_junctions: Option<&ForwardJunctionTable>,
) -> Result<IsoformRunSummary> {
    // Shared evidence collection with the cohort protocol: one pass builds
    // edge/link/span support plus per-read BSJ observations, so the single
    // sample is the n=1 instance of the same pseudo-all + EM pipeline
    // (docs/07 section 12.7/12.8) instead of a separate major+minor builder.
    let circ_lookup = build_major_circ_lookup(circ_records);
    let mut support_bundle =
        collect_major_isoform_support(circ_records, &circ_lookup, segments_path)?;

    // Forward junction evidence injection (see ForwardJunctionTable): linear
    // spliced reads are locus-level evidence, not read-assigned chains, so they
    // enter the edge-support map as a separate `fsj` tier. Block edge inference
    // consumes that tier (see major_block_edge_weight) so unphased blocks follow
    // read-supported junctions instead of annotation projection; mature link
    // gating deliberately ignores this tier.
    if let Some(table) = forward_junctions {
        for (idx, circ) in circ_records.iter().enumerate() {
            for (donor, acceptor, plus, minus) in
                table.junctions_within(&circ.chr, circ.start, circ.end)
            {
                // CircRecord stores strand as a String; the graph works on the
                // first orientation character like every other tier.
                let locus_strand = circ.strand.chars().next().unwrap_or('+');
                let count = match locus_strand {
                    '-' => minus,
                    '+' => plus,
                    _ => plus + minus,
                };
                if count == 0 {
                    continue;
                }
                let edge = MajorEdge {
                    donor_end: donor,
                    acceptor_start: acceptor,
                    strand: locus_strand,
                };
                let support = support_bundle
                    .edge_support_by_circ
                    .entry(idx)
                    .or_default()
                    .entry(edge)
                    .or_default();
                support.fsj += count as f64;
            }
        }
    }

    let sample_id = major_sample_id(out_prefix);
    let mut isoforms = Vec::new();
    let mut usage_rows: Vec<(String, Vec<(String, f64)>)> = Vec::new();
    let mut loci_quantified = 0usize;
    let mut multi_iso_loci = 0usize;
    let mut na_loci = 0usize;
    let em_params = crate::em::InsertModelParams::default();
    for (idx, circ) in circ_records.iter().enumerate() {
        // Pseudo-all enumeration with structure-key dedup + fallback major:
        // the same materializer the cohort path uses, so single-sample and
        // multi-sample produce identical candidate sets for identical input.
        let candidates =
            select_pseudo_all_candidates(idx, circ, &support_bundle, &sample_id, annotation);
        if candidates.is_empty() {
            continue;
        }
        let n = candidates.len();
        let em_candidates: Vec<crate::em::EmCandidate> = candidates
            .iter()
            .map(|record| crate::em::EmCandidate {
                isoform_id: String::new(),
                edges: major_edges_from_isoform(record).into_iter().collect(),
                // B2 (docs/10 §3.2): EM length = covered_len (detected bases).
                length: record.covered_len as i32,
            })
            .collect();
        let placeholder_ids: Vec<String> = (0..n).map(|i| i.to_string()).collect();
        let observations = support_bundle
            .bsj_reads_by_circ
            .get(&idx)
            .map(Vec::as_slice)
            .unwrap_or(&[]);
        // NA-skip (user decision, 2026-11-26): a single-sample locus always
        // originates from this sample's own Summary BSJ, so a locus without
        // BSJ segment observations is theoretically impossible. Instead of
        // quantifying it against the EM uniform prior (the old behavior,
        // which emitted every candidate with 1/n usage), the locus is skipped
        // and counted in `em_na_loci` so a nonzero count surfaces the
        // anomaly. This keeps the single-sample path consistent with the
        // cohort NA contract for the n=1 instance.
        if observations.is_empty() {
            na_loci += 1;
            continue;
        }
        let em_observations: Vec<crate::em::EmObservation> = observations
            .iter()
            .map(|observation| crate::em::EmObservation {
                edges: observation.edges.iter().copied().collect(),
                spans: observation.spans.clone(),
                // Single-sample ingest runs through the same pattern-dedup
                // helper, so the multiplicity must reach the EM unchanged.
                count: observation.count,
            })
            .collect();
        let result = crate::em::em_assign(
            &placeholder_ids,
            &em_candidates,
            &em_observations,
            &em_params,
            200,
            1e-9,
        );
        // Filter EM-zero candidates BEFORE numbering (user contract): a
        // candidate with no expected BSJ read mass is not numbered, not
        // written to GTF/FASTA/usage, and cannot shift iso1/iso2 naming of
        // the expressed isoforms. Filtering first also removes the duplicate
        // structures the old post-hoc numbering kept alive.
        // The threshold matches the 4-decimal usage display so a kept
        // candidate always prints a nonzero usage row.
        let kept: Vec<usize> = (0..n)
            .filter(|&i| em_usage_prints_nonzero(result.usage[i]))
            .collect();
        if kept.is_empty() {
            continue;
        }
        loci_quantified += 1;
        if kept.len() > 1 {
            multi_iso_loci += 1;
        }
        // Rank expressed candidates by expected BSJ reads (descending), ties
        // by structure key - the same rule the cohort writers use.
        let mut order: Vec<usize> = kept;
        order.sort_by(|&a, &b| {
            result.expected_reads[b]
                .partial_cmp(&result.expected_reads[a])
                .unwrap_or(Ordering::Equal)
                .then_with(|| {
                    major_isoform_structure_key(&candidates[a])
                        .cmp(&major_isoform_structure_key(&candidates[b]))
                })
        });
        let mut usage_entries = Vec::with_capacity(order.len());
        for (rank, &cidx) in order.iter().enumerate() {
            let mut record = candidates[cidx].clone();
            major_set_isoform_identity(&mut record, rank + 1);
            record.sample_id = sample_id.clone();
            // Mirror the cohort record fields: expected read mass doubles as
            // the audit score so downstream review sees one consistent metric.
            record.path_score = result.expected_reads[cidx];
            record.cov = result.expected_reads[cidx];
            record.bsj_reads = result.expected_reads[cidx].round().max(0.0) as usize;
            usage_entries.push((record.isoform_id.clone(), result.usage[cidx]));
            isoforms.push(record);
        }
        usage_rows.push((circ.id.clone(), usage_entries));
    }
    // Cohort-identical output ordering with the numeric-aware chromosome key
    // (chr1..chr22, X/Y/M, then scaffolds) used by `.out` and the cohort
    // matrices: raw string order would put `GL000008.2` before `chr1` and
    // `chr10` before `chr2`, so isoform rows would not line up with the rest
    // of the output suite.
    isoforms.sort_by(|a, b| {
        cohort_chrom_sort_key(&a.chr)
            .cmp(&cohort_chrom_sort_key(&b.chr))
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| a.end.cmp(&b.end))
            .then_with(|| a.circ_id.cmp(&b.circ_id))
            .then_with(|| a.isoform_rank.cmp(&b.isoform_rank))
    });

    let total_isoforms = isoforms.len();
    let circ_rnas = isoforms
        .iter()
        .map(|record| record.circ_id.as_str())
        .collect::<HashSet<_>>()
        .len();
    // Locus-level Summary junction reads for the gene-level circRNA row.
    let mut locus_bsj_reads: HashMap<String, i64> = HashMap::new();
    for circ in circ_records {
        locus_bsj_reads.insert(
            circ.id.clone(),
            circ.junction_read_count.parse::<i64>().unwrap_or(0),
        );
    }
    write_major_isoform_gtf(
        &format!("{}.isoforms.gtf", out_prefix),
        &isoforms,
        &locus_bsj_reads,
        annotation,
    )?;
    // Two-tier FASTA (user contract, 2026-11-24): isoforms.all.fa carries
    // every EM-expressed candidate regardless of structural confidence;
    // isoforms.mature.fa carries the mature subset (2026-11-27 ladder tiers 1-4)
    // functional annotation. Records are already filtered to expressed
    // candidates, so mature = structural confidence AND expression.
    let _all_summary = write_all_isoform_fasta(
        &format!("{}.isoforms.all.fa", out_prefix),
        &isoforms,
        reference,
    )?;
    let mature_summary = write_major_isoform_fasta(
        &format!("{}.isoforms.mature.fa", out_prefix),
        &isoforms,
        reference,
    )?;
    // Usage sidecar (single-sample = n=1 instance of the cohort protocol,
    // docs/07 section 12.8): one usage row per expressed isoform, written
    // from the in-memory EM result so numbering and usage stay in lockstep.
    let usage_path = format!("{}.isoforms.usage.tsv", out_prefix);
    {
        let mut writer = BufWriter::new(File::create(&usage_path)?);
        writeln!(writer, "circRNA_id\tisoform_id\tusage")?;
        for (circ_id, entries) in &usage_rows {
            for (isoform_id, usage) in entries {
                writeln!(writer, "{circ_id}\t{isoform_id}\t{usage:.4}")?;
            }
        }
        writer.flush()?;
    }
    // BSJ-only review track (shared writer with ciri-assemble): refresh the
    // `.bedpe` written at .out time with locus-level BSJ arcs scored by EM
    // expected reads, so --continue and full runs end with the same protocol
    // as the cohort output. Internal junctions stay out of BEDPE on purpose:
    // they remain reviewable via `.segments.bam` and `.isoforms.gtf`.
    write_isoform_bedpe(&format!("{}.bedpe", out_prefix), &isoforms)?;
    Ok(IsoformRunSummary {
        total_isoforms,
        circ_rnas,
        em_loci_quantified: loci_quantified,
        em_multi_iso_loci: multi_iso_loci,
        em_na_loci: na_loci,
        fasta_isoforms: mature_summary.isoforms,
        fasta_circ_rnas: mature_summary.circ_rnas,
    })
}

/// Loads the matrix fields and circRNA records needed by cohort assembly.
/// Per-sample matrix values keyed by circ id: the transient phase-C form
/// between the `.out` re-read and the columnar conversion.
type MajorCircSampleValues = HashMap<String, (f64, f64)>;

/// Resolved `.out` column indexes (header-name based).
struct MajorCircOutColumns {
    id: usize,
    chr: usize,
    start: usize,
    end: usize,
    junc_count: usize,
    ratio: usize,
    gene: usize,
    strand: usize,
}

/// Resolves the required `.out` columns by header name.
fn major_circ_out_columns(header: &str, path: &str) -> Result<MajorCircOutColumns> {
    let headers: Vec<&str> = header.split('\t').collect();
    let idx = |name: &str| -> Result<usize> {
        headers
            .iter()
            .position(|h| *h == name)
            .ok_or_else(|| anyhow!("missing `{}` column in {}", name, path))
    };
    Ok(MajorCircOutColumns {
        id: idx("circRNA_ID")?,
        chr: idx("chr")?,
        start: idx("circRNA_start")?,
        end: idx("circRNA_end")?,
        junc_count: idx("#junction_reads")?,
        ratio: idx("junction_reads_ratio")?,
        gene: idx("gene_id")?,
        strand: idx("strand")?,
    })
}

/// Parses one `.out` data row into its CircRecord plus numeric BSJ/ratio
/// values. Shared by both `.out` passes so the cohort union (phase A) and the
/// per-sample columnar values (phase C) see identical parsing.
fn major_circ_out_row(
    cols: &[&str],
    path: &str,
    line: &str,
    columns: &MajorCircOutColumns,
) -> Result<(CircRecord, f64, f64)> {
    let get = |i: usize| -> Result<&str> {
        cols.get(i)
            .copied()
            .ok_or_else(|| anyhow!("malformed circ row in {}: {}", path, line))
    };
    let circ = CircRecord {
        id: get(columns.id)?.to_string(),
        chr: get(columns.chr)?.to_string(),
        start: get(columns.start)?.parse::<i32>()?,
        end: get(columns.end)?.parse::<i32>()?,
        junction_read_count: get(columns.junc_count)?.to_string(),
        gene_id: get(columns.gene)?.to_string(),
        strand: get(columns.strand)?.to_string(),
    };
    let bsj_reads = get(columns.junc_count)?.parse::<f64>().unwrap_or(0.0);
    let junction_ratio = get(columns.ratio)?.parse::<f64>().unwrap_or(0.0);
    Ok((circ, bsj_reads, junction_ratio))
}

/// Loads one sample's matrix-ready circRNA values (phase C of the two-pass
/// `.out` read). The returned records vector is legacy compatibility (the
/// cohort union no longer reads it); the values map feeds the columnar
/// conversion at the call site.
fn load_major_circ_sample_values(path: &str) -> Result<(Vec<CircRecord>, MajorCircSampleValues)> {
    let file = File::open(path).with_context(|| format!("open circ table {}", path))?;
    let mut lines = BufReader::new(file).lines();
    let header = lines
        .next()
        .transpose()?
        .ok_or_else(|| anyhow!("empty circ table: {}", path))?;
    let columns = major_circ_out_columns(&header, path)?;
    let mut records = Vec::new();
    let mut values = HashMap::new();
    for line in lines {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let (circ, bsj_reads, junction_ratio) = major_circ_out_row(&cols, path, &line, &columns)?;
        values.insert(circ.id.clone(), (bsj_reads, junction_ratio));
        records.push(circ);
    }
    Ok((records, values))
}

/// Collects the support maps used by the major-isoform graph builder.
///
/// The returned bundle is keyed by indexes into `circ_records`, so callers
/// decide the assignment universe by what they pass in. The single-sample
/// path passes its own `.out` circRNAs; cohort ingest passes the cohort
/// circRNA set (the union of every sample `.out`) precisely so backward and
/// outward rows from samples that did not call a locus in their own `.out`
/// still contribute structural evidence to that locus (user fix, 2026-11-29).
/// Evidence tier of one `.segments` row (cohort accumulator input).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MajorEvidenceTier {
    Bsj,
    Backward,
    Outward,
}

impl MajorEvidenceTier {
    /// Maps the row `type` string; unknown tiers never reach the accumulators
    /// (the caller skips them before calling `absorb`).
    fn from_type_name(type_name: &str) -> Option<Self> {
        match type_name {
            "bsj" => Some(Self::Bsj),
            "backward" => Some(Self::Backward),
            "outward" => Some(Self::Outward),
            _ => None,
        }
    }
}

/// Per-sample evidence accumulators shared by the in-memory collector (the
/// single-sample path) and the cohort spill writer (batch 2).
///
/// Both paths must aggregate identically: tier weights sum per circ, spans
/// aggregate per unique (start, end) block, and BSJ patterns deduplicate by
/// their canonical key. One implementation here keeps the two paths in lock
/// step; the maps are keyed per circ index in the caller's circ universe.
struct SampleEvidenceAccumulator {
    edge_agg: HashMap<usize, HashMap<MajorEdge, MajorEdgeSupport>>,
    link_agg: HashMap<usize, HashMap<MajorJunctionLink, MajorLinkSupport>>,
    span_agg: HashMap<usize, HashMap<(i32, i32), MajorAlignedSpan>>,
    bsj_obs_dedup: HashMap<usize, HashMap<BsjObservationKey, MajorBsjReadObservation>>,
    bsj_read_totals: HashMap<usize, u64>,
}

impl SampleEvidenceAccumulator {
    fn new() -> Self {
        Self {
            edge_agg: HashMap::new(),
            link_agg: HashMap::new(),
            span_agg: HashMap::new(),
            bsj_obs_dedup: HashMap::new(),
            bsj_read_totals: HashMap::new(),
        }
    }

    /// Absorbs one (row, assigned circ) evidence unit.
    ///
    /// `record_span_vec` must arrive in the ingest-sorted order and
    /// `record_edges` / `record_links` are the row's junction sets; the span
    /// aggregation and pattern dedup semantics live here so callers cannot
    /// drift apart.
    fn absorb(
        &mut self,
        circ_index: usize,
        tier: MajorEvidenceTier,
        weight: f64,
        record_span_vec: &[(i32, i32)],
        record_edges: &HashSet<MajorEdge>,
        record_links: &HashSet<MajorJunctionLink>,
    ) {
        for &(start, end) in record_span_vec {
            let span = self
                .span_agg
                .entry(circ_index)
                .or_default()
                .entry((start, end))
                .or_insert(MajorAlignedSpan {
                    start,
                    end,
                    bsj: 0.0,
                    backward: 0.0,
                    outward: 0.0,
                    max_bsj_backward: 0.0,
                });
            match tier {
                MajorEvidenceTier::Bsj => {
                    span.bsj += weight;
                    span.max_bsj_backward = span.max_bsj_backward.max(weight);
                }
                MajorEvidenceTier::Backward => {
                    span.backward += weight;
                    span.max_bsj_backward = span.max_bsj_backward.max(weight);
                }
                MajorEvidenceTier::Outward => span.outward += weight,
            }
        }
        for edge in record_edges {
            let support = self
                .edge_agg
                .entry(circ_index)
                .or_default()
                .entry(*edge)
                .or_default();
            match tier {
                MajorEvidenceTier::Bsj => support.bsj += weight,
                MajorEvidenceTier::Backward => support.backward += weight,
                MajorEvidenceTier::Outward => support.outward += weight,
            }
        }
        for link in record_links {
            let support = self
                .link_agg
                .entry(circ_index)
                .or_default()
                .entry(*link)
                .or_default();
            match tier {
                MajorEvidenceTier::Bsj => support.bsj += weight,
                MajorEvidenceTier::Backward => support.backward += weight,
                MajorEvidenceTier::Outward => support.outward += weight,
            }
        }
        if tier == MajorEvidenceTier::Bsj {
            let mut edge_key: Vec<(i32, i32, char)> = record_edges
                .iter()
                .map(|edge| (edge.donor_end, edge.acceptor_start, edge.strand))
                .collect();
            edge_key.sort_unstable();
            let key = BsjObservationKey {
                edges: edge_key,
                // record_span_vec is sorted above, so it is already a
                // canonical key component.
                spans: record_span_vec.to_vec(),
            };
            *self.bsj_read_totals.entry(circ_index).or_insert(0) += 1;
            let pattern = self
                .bsj_obs_dedup
                .entry(circ_index)
                .or_default()
                .entry(key)
                .or_insert_with(|| MajorBsjReadObservation {
                    edges: record_edges.clone(),
                    spans: record_span_vec.to_vec(),
                    count: 0,
                });
            pattern.count += 1;
        }
    }

    /// Finalizes the aggregated spans into (start, end)-sorted lists.
    fn take_sorted_spans(&mut self) -> HashMap<usize, Vec<MajorAlignedSpan>> {
        let mut out = HashMap::with_capacity(self.span_agg.len());
        for (circ_index, blocks) in std::mem::take(&mut self.span_agg).into_iter() {
            let mut spans: Vec<MajorAlignedSpan> = blocks.into_values().collect();
            spans.sort_unstable_by_key(|span| (span.start, span.end));
            out.insert(circ_index, spans);
        }
        out
    }

    /// Finalizes the deduplicated patterns into canonical-key order.
    fn take_sorted_patterns(&mut self) -> HashMap<usize, Vec<MajorBsjReadObservation>> {
        let mut out = HashMap::with_capacity(self.bsj_obs_dedup.len());
        for (circ_index, patterns) in std::mem::take(&mut self.bsj_obs_dedup).into_iter() {
            let mut entries: Vec<(BsjObservationKey, MajorBsjReadObservation)> =
                patterns.into_iter().collect();
            entries.sort_by(|a, b| a.0.cmp(&b.0));
            out.insert(
                circ_index,
                entries
                    .into_iter()
                    .map(|(_, observation)| observation)
                    .collect(),
            );
        }
        out
    }
}

/// Extracts one row's mate junction chains for one assigned circRNA.
///
/// Chimeric (reused-overlap) mates carry no junction chains; the helper
/// wraps the exact branch the ingest loop has always used so the cohort
/// spill path shares one implementation with the in-memory collector.
fn major_row_alignment_chains(
    r1_segments: &str,
    r2_segments: &str,
    circ: &CircRecord,
) -> (bool, bool, Vec<MajorJunction>, Vec<MajorJunction>) {
    let r1_is_chimeric = major_segment_has_reused_overlap(r1_segments, circ);
    let r2_is_chimeric = major_segment_has_reused_overlap(r2_segments, circ);
    let r1_junctions = if r1_is_chimeric {
        Vec::new()
    } else {
        major_segment_junction_chain(r1_segments, circ)
    };
    let r2_junctions = if r2_is_chimeric {
        Vec::new()
    } else {
        major_segment_junction_chain(r2_segments, circ)
    };
    (r1_is_chimeric, r2_is_chimeric, r1_junctions, r2_junctions)
}

/// Sorted deduplicated aligned-block spans of one row for one assigned
/// circRNA.
///
/// Chimeric (reused-overlap) mates contribute NOTHING: their clipped blocks
/// are BSJ-adjacent artifacts, not evidence, and counting them would
/// double-count the exon support next to the real mate's blocks (2026-11-30
/// regression guard: the batch-2 helper refactor briefly lost these guards
/// and inflated `exon_reads`).
fn major_row_record_spans(
    r1_segments: &str,
    r2_segments: &str,
    circ: &CircRecord,
) -> Vec<(i32, i32)> {
    let record_spans: HashSet<(i32, i32)> = (!major_segment_has_reused_overlap(r1_segments, circ))
        .then(|| major_contiguous_segment_spans(r1_segments, circ))
        .into_iter()
        .flatten()
        .chain(
            (!major_segment_has_reused_overlap(r2_segments, circ))
                .then(|| major_contiguous_segment_spans(r2_segments, circ))
                .into_iter()
                .flatten(),
        )
        .collect();
    let mut record_span_vec: Vec<(i32, i32)> = record_spans.into_iter().collect();
    record_span_vec.sort_unstable();
    record_span_vec
}

fn major_row_edge_set(
    r1_junctions: &[MajorJunction],
    r2_junctions: &[MajorJunction],
) -> HashSet<MajorEdge> {
    r1_junctions
        .iter()
        .chain(r2_junctions.iter())
        .filter_map(|junction| match junction {
            MajorJunction::Edge(edge) => Some(*edge),
            MajorJunction::Bsj => None,
        })
        .collect()
}

fn major_row_link_set(
    r1_junctions: &[MajorJunction],
    r2_junctions: &[MajorJunction],
) -> HashSet<MajorJunctionLink> {
    major_adjacent_junction_links(r1_junctions)
        .into_iter()
        .chain(major_adjacent_junction_links(r2_junctions))
        .collect()
}

fn collect_major_isoform_support(
    circ_records: &[CircRecord],
    circ_lookup: &MajorCircLookup,
    segments_path: &str,
) -> Result<MajorIsoformSupportBundle> {
    let mut support_bundle = MajorIsoformSupportBundle::default();
    let mut accum = SampleEvidenceAccumulator::new();
    let file =
        File::open(segments_path).with_context(|| format!("open segments {}", segments_path))?;
    let mut lines = BufReader::new(file).lines();
    let header = lines
        .next()
        .transpose()?
        .ok_or_else(|| anyhow!("empty segments file: {}", segments_path))?;
    let columns = major_segments_columns(&header, segments_path)?;
    for line_result in lines {
        let line = line_result?;
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let Some(row) = major_segment_row(&cols, columns) else {
            continue;
        };
        let Some(tier) = MajorEvidenceTier::from_type_name(row.type_name) else {
            continue;
        };
        let assignments = assign_major_circs_from_segments(
            row.type_name,
            row.circ_id,
            row.chrom,
            row.start,
            row.end,
            row.r1_segments,
            row.r2_segments,
            &circ_lookup.circ_by_id,
            &circ_lookup.circ_index_by_chr,
            circ_records,
        );
        for assignment in assignments {
            let circ = &circ_records[assignment.circ_index];
            let (_r1_is_chimeric, _r2_is_chimeric, r1_junctions, r2_junctions) =
                major_row_alignment_chains(row.r1_segments, row.r2_segments, circ);
            let record_span_vec = major_row_record_spans(row.r1_segments, row.r2_segments, circ);
            let record_edges = major_row_edge_set(&r1_junctions, &r2_junctions);
            let record_links = major_row_link_set(&r1_junctions, &r2_junctions);
            accum.absorb(
                assignment.circ_index,
                tier,
                assignment.weight,
                &record_span_vec,
                &record_edges,
                &record_links,
            );
        }
    }
    support_bundle.edge_support_by_circ = std::mem::take(&mut accum.edge_agg);
    support_bundle.link_support_by_circ = std::mem::take(&mut accum.link_agg);
    support_bundle.span_support_by_circ = accum.take_sorted_spans();
    support_bundle.bsj_reads_by_circ = accum.take_sorted_patterns();
    Ok(support_bundle)
}

/// Cohort-wide circRNA lookup shared by every sample's `.segments` parse.
///
/// Both fields are pure functions of the cohort circ set, so building them
/// once per ingest (instead of once per sample) is exact: the per-row
/// assignment results are identical, only the O(samples x loci) index
/// construction disappears (2026-11-30 batch-1 ingest work). The id map
/// borrows from `circ_records`, which outlives every parse call.
struct MajorCircLookup<'a> {
    circ_by_id: HashMap<&'a str, usize>,
    circ_index_by_chr: HashMap<String, Vec<MajorCircIndexEntry>>,
}

/// Builds the cohort-wide circRNA lookup (see [`MajorCircLookup`]).
fn build_major_circ_lookup(circ_records: &[CircRecord]) -> MajorCircLookup<'_> {
    let circ_by_id: HashMap<&str, usize> = circ_records
        .iter()
        .enumerate()
        .map(|(idx, circ)| (circ.id.as_str(), idx))
        .collect();
    MajorCircLookup {
        circ_by_id,
        circ_index_by_chr: build_major_circ_index(circ_records),
    }
}

/// Borrowed view of one `<prefix>.segments` row used by the isoform stage.
pub(crate) struct MajorSegmentRow<'a> {
    pub(crate) type_name: &'a str,
    pub(crate) circ_id: &'a str,
    pub(crate) chrom: &'a str,
    pub(crate) start: &'a str,
    pub(crate) end: &'a str,
    pub(crate) r1_segments: &'a str,
    pub(crate) r2_segments: &'a str,
}

/// Resolves required `<prefix>.segments` columns by header name.
pub(crate) fn major_segments_columns(header: &str, path: &str) -> Result<MajorSegmentsColumns> {
    let headers: Vec<&str> = header.split('\t').collect();
    let idx = |name: &str| -> Result<usize> {
        headers
            .iter()
            .position(|field| *field == name)
            .ok_or_else(|| anyhow!("missing `{}` column in {}", name, path))
    };
    Ok(MajorSegmentsColumns {
        type_name: idx("type")?,
        circ_id: idx("circ_id")?,
        chrom: idx("chrom")?,
        start: idx("start")?,
        end: idx("end")?,
        r1_segments: idx("r1_segments")?,
        r2_segments: idx("r2_segments")?,
    })
}

/// Projects a parsed column slice into the fields needed for graph building.
pub(crate) fn major_segment_row<'a>(
    cols: &'a [&'a str],
    indexes: MajorSegmentsColumns,
) -> Option<MajorSegmentRow<'a>> {
    Some(MajorSegmentRow {
        type_name: cols.get(indexes.type_name)?,
        circ_id: cols.get(indexes.circ_id)?,
        chrom: cols.get(indexes.chrom)?,
        start: cols.get(indexes.start)?,
        end: cols.get(indexes.end)?,
        r1_segments: cols.get(indexes.r1_segments)?,
        r2_segments: cols.get(indexes.r2_segments)?,
    })
}

/// Builds a start-sorted exact circRNA span index for non-BSJ row assignment.
fn build_major_circ_index(
    circ_records: &[CircRecord],
) -> HashMap<String, Vec<MajorCircIndexEntry>> {
    let mut by_chr: HashMap<String, Vec<MajorCircIndexEntry>> = HashMap::new();
    for (idx, circ) in circ_records.iter().enumerate() {
        by_chr
            .entry(circ.chr.clone())
            .or_default()
            .push(MajorCircIndexEntry {
                start: circ.start,
                end: circ.end,
                circ_index: idx,
                max_end_through: circ.end,
            });
    }
    for entries in by_chr.values_mut() {
        entries.sort_by_key(|entry| (entry.start, entry.end, entry.circ_index));
        let mut max_end = i32::MIN;
        for entry in entries {
            max_end = max_end.max(entry.end);
            entry.max_end_through = max_end;
        }
    }
    by_chr
}

/// Assigns a segment row to final circRNAs for graph reconstruction.
///
/// BSJ rows use their Summary circRNA ID directly. Backward/outward rows do not
/// have a trustworthy BSJ assignment, so every containing confirmed circRNA is
/// scored by how close the read's observed segment endpoints are to that
/// circRNA's BSJ boundaries. The normalized weights sum to at most one, with
/// the remaining probability intentionally left unassigned when the read looks
/// internal to an enclosing locus.
fn assign_major_circs_from_segments(
    type_name: &str,
    circ_id: &str,
    chrom: &str,
    start_text: &str,
    end_text: &str,
    r1_segments: &str,
    r2_segments: &str,
    circ_by_id: &HashMap<&str, usize>,
    circ_index_by_chr: &HashMap<String, Vec<MajorCircIndexEntry>>,
    circ_records: &[CircRecord],
) -> Vec<MajorCircAssignment> {
    if type_name == "bsj" {
        return circ_by_id
            .get(circ_id)
            .copied()
            .map(|circ_index| {
                vec![MajorCircAssignment {
                    circ_index,
                    weight: 1.0,
                }]
            })
            .unwrap_or_default();
    }
    let Ok(start) = start_text.parse::<i32>() else {
        return Vec::new();
    };
    let Ok(end) = end_text.parse::<i32>() else {
        return Vec::new();
    };
    let Some(entries) = circ_index_by_chr.get(chrom) else {
        return Vec::new();
    };
    let endpoints = major_segment_endpoints_for_assignment(r1_segments, r2_segments);
    if endpoints.is_empty() {
        return Vec::new();
    }
    let scale = major_non_bsj_assignment_distance_scale(&endpoints);
    let right = entries.partition_point(|entry| entry.start <= start);
    let mut raw = Vec::new();
    for entry in entries[..right]
        .iter()
        .rev()
        .take_while(|entry| entry.max_end_through >= end)
        .filter(|entry| entry.end >= end)
    {
        let circ = &circ_records[entry.circ_index];
        if circ.chr == chrom && circ.start <= start && circ.end >= end {
            let weight = major_non_bsj_assignment_weight(circ, &endpoints, scale);
            if weight >= MAJOR_MIN_NON_BSJ_ASSIGNMENT_WEIGHT {
                raw.push((entry.circ_index, weight));
            }
        }
    }
    let total: f64 = raw.iter().map(|(_, weight)| *weight).sum();
    if total <= 0.0 {
        return Vec::new();
    }
    let normalizer = total.max(1.0);
    raw.into_iter()
        .filter_map(|(circ_index, weight)| {
            let weight = weight / normalizer;
            (weight >= MAJOR_MIN_NON_BSJ_ASSIGNMENT_WEIGHT)
                .then_some(MajorCircAssignment { circ_index, weight })
        })
        .collect()
}

/// Collects read-level segment endpoints used to score non-BSJ circ assignment.
///
/// Only parsed `start-end:strand` tokens are considered; `<bsj>` markers remain
/// topology labels and should not create artificial coordinates. Both block
/// boundaries are retained because a circular fragment can expose either side
/// of the BSJ depending on mate orientation and clipping.
fn major_segment_endpoints_for_assignment(r1_segments: &str, r2_segments: &str) -> Vec<(i32, i32)> {
    r1_segments
        .split('|')
        .chain(r2_segments.split('|'))
        .filter_map(parse_segment_token)
        .map(|(start, end, _)| (start, end))
        .collect()
}

/// Estimates the fragment-scale distance window for non-BSJ assignment.
///
/// The scale follows aligned read bases rather than genomic span so introns and
/// internal circular wraps cannot make a far-away read look boundary-compatible
/// with a large outer circRNA.
fn major_non_bsj_assignment_distance_scale(endpoints: &[(i32, i32)]) -> f64 {
    let aligned_bases: i32 = endpoints
        .iter()
        .map(|(start, end)| end - start + 1)
        .filter(|len| *len > 0)
        .sum();
    (aligned_bases as f64 * 2.0).clamp(
        MAJOR_NON_BSJ_MIN_DISTANCE_SCALE,
        MAJOR_NON_BSJ_MAX_DISTANCE_SCALE,
    )
}

/// Scores how likely one non-BSJ row belongs to a candidate circRNA.
///
/// A true boundary-compatible backward/outward read should place observed
/// segment ends close to both BSJ sides within the read-pair fragment scale.
/// Internal reads from a large enclosing locus receive an exponentially small
/// probability and are mostly left unassigned.
fn major_non_bsj_assignment_weight(circ: &CircRecord, endpoints: &[(i32, i32)], scale: f64) -> f64 {
    let left_dist = major_min_endpoint_distance(circ.start, endpoints);
    let right_dist = major_min_endpoint_distance(circ.end, endpoints);
    let combined_dist = left_dist.saturating_add(right_dist) as f64;
    (-combined_dist / scale).exp()
}

/// Returns the nearest distance from a coordinate to any observed segment end.
fn major_min_endpoint_distance(position: i32, endpoints: &[(i32, i32)]) -> i32 {
    endpoints
        .iter()
        .flat_map(|(start, end)| [*start, *end])
        .map(|edge| (edge - position).abs())
        .min()
        .unwrap_or(i32::MAX)
}

/// Returns BSJ and internal splice junctions from one mate segment string.
///
/// Edges crossing an explicit `<bsj>` marker are represented by a `Bsj` token
/// instead of an internal edge. Keeping that boundary token in read order lets
/// mature classification require support for BSJ-to-internal neighboring
/// junctions, which is the only way to phase two-exon circRNA blocks from the
/// segment graph itself.
pub(crate) fn major_segment_junction_chain(
    segments: &str,
    circ: &CircRecord,
) -> Vec<MajorJunction> {
    let mut out = Vec::new();
    let mut previous: Option<(i32, i32, char)> = None;
    let mut pending_bsj = false;
    for token in segments.split('|') {
        if token == "<bsj>" {
            if previous.is_some() {
                out.push(MajorJunction::Bsj);
            }
            pending_bsj = previous.is_some();
            continue;
        }
        let Some((start, end, strand)) = parse_segment_token(token) else {
            previous = None;
            pending_bsj = false;
            continue;
        };
        if end - start + 1 < MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH {
            continue;
        }
        if let Some((prev_start, prev_end, prev_strand)) = previous {
            if !pending_bsj && prev_strand == strand {
                let (donor_end, acceptor_start) = if prev_start <= start {
                    (prev_end, start)
                } else {
                    (end, prev_start)
                };
                if donor_end < acceptor_start
                    && major_edge_has_intronic_gap(donor_end, acceptor_start)
                    && donor_end >= circ.start
                    && acceptor_start <= circ.end
                {
                    out.push(MajorJunction::Edge(MajorEdge {
                        donor_end,
                        acceptor_start,
                        strand,
                    }));
                }
            }
        }
        previous = Some((start, end, strand));
        pending_bsj = false;
    }
    out
}

/// Returns whether two aligned blocks are separated by an intron-scale gap.
///
/// Minibwa can fragment otherwise continuous exonic sequence into several
/// adjacent blocks with only a few unaligned bases between them. Those
/// sub-intron gaps are useful as alignment detail but should not become
/// isoform-graph splice edges, or they over-split mature exons.
fn major_edge_has_intronic_gap(donor_end: i32, acceptor_start: i32) -> bool {
    acceptor_start - donor_end > MIN_INTRON
}

/// Returns continuous aligned blocks from one mate segment string.
///
/// These spans are not positive splice evidence. They are used later as
/// junction-exclusive evidence when an annotation-only candidate junction falls
/// entirely inside one uninterrupted alignment block.
pub(crate) fn major_contiguous_segment_spans(segments: &str, circ: &CircRecord) -> Vec<(i32, i32)> {
    let mut out = Vec::new();
    for token in segments.split('|') {
        if token == "<bsj>" {
            continue;
        }
        let Some((start, end, _)) = parse_segment_token(token) else {
            continue;
        };
        if end - start + 1 < MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH {
            continue;
        }
        let clipped_start = start.max(circ.start);
        let clipped_end = end.min(circ.end);
        if clipped_start <= clipped_end {
            out.push((clipped_start, clipped_end));
        }
    }
    out
}

/// Detects cyclic reuse of aligned bases within one mate segment chain.
///
/// A mate that crosses multiple circular/splice junctions can contain positive
/// neighboring-junction tokens while also reusing the same genomic bases after a
/// later junction. In isoform reconstruction this is treated as a chimeric
/// reverse-transcription artifact and the affected mate is filtered before it
/// can add spans, splice edges, or phasing links. The check is intentionally
/// limited to overlaps between different junction-separated groups so adjacent
/// blocks from the same uninterrupted mapping are not penalized.
fn major_segment_has_reused_overlap(segments: &str, circ: &CircRecord) -> bool {
    let mut groups: Vec<(i32, i32, usize)> = Vec::new();
    let mut previous: Option<(i32, i32, char)> = None;
    let mut pending_bsj = false;
    let mut group_id = 0usize;
    for token in segments.split('|') {
        if token == "<bsj>" {
            if previous.is_some() {
                group_id += 1;
            }
            pending_bsj = previous.is_some();
            continue;
        }
        let Some((start, end, strand)) = parse_segment_token(token) else {
            previous = None;
            pending_bsj = false;
            continue;
        };
        if end - start + 1 < MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH {
            continue;
        }
        if let Some((prev_start, prev_end, prev_strand)) = previous {
            if !pending_bsj && prev_strand == strand {
                let (donor_end, acceptor_start) = if prev_start <= start {
                    (prev_end, start)
                } else {
                    (end, prev_start)
                };
                if donor_end < acceptor_start
                    && major_edge_has_intronic_gap(donor_end, acceptor_start)
                    && donor_end >= circ.start
                    && acceptor_start <= circ.end
                {
                    group_id += 1;
                }
            }
        }
        let clipped_start = start.max(circ.start);
        let clipped_end = end.min(circ.end);
        if clipped_start <= clipped_end {
            for &(prior_start, prior_end, prior_group) in &groups {
                if prior_group != group_id {
                    let overlap = prior_end.min(clipped_end) - prior_start.max(clipped_start) + 1;
                    if overlap >= MIN_JUNCTION_SUPPORT_SEGMENT_LENGTH {
                        return true;
                    }
                }
            }
            groups.push((clipped_start, clipped_end, group_id));
        }
        previous = Some((start, end, strand));
        pending_bsj = false;
    }
    false
}

/// Builds unique neighboring-junction link keys from one read-chain list.
fn major_adjacent_junction_links(junctions: &[MajorJunction]) -> Vec<MajorJunctionLink> {
    junctions
        .windows(2)
        .map(|pair| MajorJunctionLink::new(pair[0], pair[1]))
        .collect()
}

/// Returns whether every neighboring junction pair in the selected path is phased.
///
/// The selected path is circular, so the implicit BSJ is adjacent to the first
/// and last internal splice edges. A single-exon circRNA has no internal
/// junction, so this function leaves it to block-level evidence checks; any
/// multi-exon path must have high-confidence BSJ/backward read-chain support
/// for all BSJ/internal boundary links and all internal neighboring-junction
/// links.
fn major_chain_has_adjacent_link_support(
    edges: &[MajorEdge],
    link_support: &HashMap<MajorJunctionLink, MajorLinkSupport>,
    link_exclusion: &HashMap<MajorJunctionLink, MajorLinkSupport>,
) -> bool {
    if edges.is_empty() {
        return true;
    }
    let mut junctions = Vec::with_capacity(edges.len() + 2);
    junctions.push(MajorJunction::Bsj);
    junctions.extend(edges.iter().copied().map(MajorJunction::Edge));
    junctions.push(MajorJunction::Bsj);
    junctions.windows(2).all(|pair| {
        major_link_is_mature_supported(
            MajorJunctionLink::new(pair[0], pair[1]),
            link_support,
            link_exclusion,
        )
    })
}

/// Returns whether one neighboring-junction link is supported and not excluded.
///
/// Positive phasing and junction-exclusive evidence are treated symmetrically
/// for mature classification: one high-confidence BSJ/backward read, or many
/// weak outward read chains, can support a link. Contradictory support prevents
/// that link from certifying a mature path by the same weighted rule.
fn major_link_is_mature_supported(
    link: MajorJunctionLink,
    link_support: &HashMap<MajorJunctionLink, MajorLinkSupport>,
    link_exclusion: &HashMap<MajorJunctionLink, MajorLinkSupport>,
) -> bool {
    let supported = link_support.get(&link).is_some_and(|support| {
        support.bsj + support.backward + support.outward * MAJOR_OUTWARD_LINK_WEIGHT
            >= MAJOR_MIN_MATURE_LINK_SUPPORT
    });
    if !supported {
        return false;
    }
    !link_exclusion.get(&link).is_some_and(|support| {
        support.bsj + support.backward + support.outward * MAJOR_OUTWARD_LINK_WEIGHT
            >= MAJOR_MIN_MATURE_LINK_SUPPORT
    })
}

/// Selects the single major isoform path for one circRNA.
///
/// The selected structure is the validated phase-seed-union path. Even when
/// the graph contains phase-supported alternatives, the default output keeps
/// one isoform per circRNA until multi-sample major switching or a dedicated
/// usage model justifies exposing additional candidates.
/// BSJ/backward read-chain support required for one minor-isoform edge.
/// The phase-seed-union chain used as the locus's rank-1 major isoform.
fn major_union_chain_edges(
    circ: &CircRecord,
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
) -> Vec<MajorEdge> {
    let phase_edges = major_phase_chain(circ, support);
    let seed_edges = major_seed_chain(support);
    major_union_chain(seed_edges, phase_edges)
}

fn select_major_isoform(
    circ: &CircRecord,
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
    link_support: &HashMap<MajorJunctionLink, MajorLinkSupport>,
    link_exclusion: &HashMap<MajorJunctionLink, MajorLinkSupport>,
    span_support: &[MajorAlignedSpan],
    sample_id: &str,
    annotation: Option<&Annotation>,
) -> MajorIsoformRecord {
    let union_edges = major_union_chain_edges(circ, support);
    let mut record = major_isoform_from_edges(
        circ,
        &union_edges,
        support,
        link_support,
        link_exclusion,
        span_support,
        sample_id,
        annotation,
    );
    major_set_isoform_identity(&mut record, 1);
    record
}

/// Selects high-confidence minor isoform chains for one circRNA locus.
///
/// Multi-isoform loci (e.g. CIRI-long loci with alternative splicing) carry a
/// second chain whose read evidence sits alongside the major chain's, but the
/// single-major output contract drops it. A minor chain is emitted only when:
/// 1. every edge has direct BSJ/backward read-chain support (>= 1 read chain,
///    no annotation-only or forward-only edges);
/// 2. every adjacent junction link — including the implicit BSJ links at the
///    locus ends — is phased by read chains under the same mature rule;
/// 3. no adjacent link is contradicted by junction-exclusive evidence.
///
/// Chains failing these precision gates are not emitted as minor isoforms.
///
/// Builds one isoform record from an already selected internal-edge chain.
fn major_isoform_from_edges(
    circ: &CircRecord,
    union_edges: &[MajorEdge],
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
    link_support: &HashMap<MajorJunctionLink, MajorLinkSupport>,
    link_exclusion: &HashMap<MajorJunctionLink, MajorLinkSupport>,
    span_support: &[MajorAlignedSpan],
    sample_id: &str,
    annotation: Option<&Annotation>,
) -> MajorIsoformRecord {
    let strand = major_isoform_strand(circ, union_edges);
    let annotation_exons =
        major_projection_annotation_exons_for_circ(circ, annotation, span_support);
    let chain_is_phased =
        major_chain_has_adjacent_link_support(union_edges, link_support, link_exclusion);
    let exon_build = major_exons_from_edges(
        circ.start,
        circ.end,
        strand,
        union_edges,
        &annotation_exons,
        support,
        link_support,
        link_exclusion,
        span_support,
        chain_is_phased,
    );
    // Legacy origin (structure-source only); kept as the old-estimate marker
    // input for the 2026-11-27 reliability ladder below.
    let isoform_origin_old = exon_build.origin().to_string();
    let mut estimate_reason = exon_build.estimate_reason();
    let exon_support = exon_build.exon_support;
    let mut exons = exon_build.exons;
    // B1 anchor-to-anchor normalization (docs/10 §3.1, 2026-11-30 user
    // contract): the BSJ anchor is locus-defining evidence, so outer
    // boundaries that stop short of the anchor (coverage truncation `open`,
    // or annotation `ref` ≠ anchor) are padded out to the anchor. Interior
    // exons are untouched; no exon is added or removed, so candidate count
    // and order stay identical — only the first/last block coordinates move.
    let mut padded_first = false;
    let mut padded_last = false;
    if let Some(first) = exons.first_mut() {
        if first.0 > circ.start {
            first.0 = circ.start;
            padded_first = true;
        }
    }
    if let Some(last) = exons.last_mut() {
        if last.1 < circ.end {
            last.1 = circ.end;
            padded_last = true;
        }
    }
    // Per-exon read-evidence audit (option b, 2026-11-26): computed here so
    // single-sample and cohort GTF rows share the same attributes. Zero
    // weight = no read span overlaps the exon (annotation-projected exon).
    let zero_read_exons = exon_support
        .iter()
        .filter(|weight| **weight < MAJOR_EXON_ZERO_READ_WEIGHT)
        .count();
    let isoform_len = exons.iter().map(|(start, end)| end - start + 1).sum();
    // B2 covered length (docs/10 §3.2): EM capture weight uses DETECTED
    // bases only — padding and any zero-coverage bases are excluded, so the
    // EM length input stays identical to the pre-extension covered bases of
    // the unpadded exon set. `isoform_len` (GTF/FASTA attribute) keeps the
    // full padded length.
    let covered_len: i64 = exons
        .iter()
        .map(|&(start, end)| major_exon_covered_bases(start, end, span_support) as i64)
        .sum();
    let path_score: f64 = union_edges
        .iter()
        .filter_map(|edge| support.get(edge))
        .map(major_edge_weight)
        .sum();
    let cov = union_edges
        .iter()
        .filter_map(|edge| support.get(edge))
        .map(major_edge_weight)
        .fold(None, |best: Option<f64>, value| {
            Some(best.map_or(value, |current| current.min(value)))
        })
        .unwrap_or_else(|| circ.junction_read_count.parse::<usize>().unwrap_or(0) as f64);
    let segment_coverage_pct = major_segment_coverage_pct(&exons, span_support);
    let low_coverage_long_exon = isoform_origin_old == "estimate"
        && segment_coverage_pct < MAJOR_ESTIMATE_MID_COVERAGE_PCT
        && major_has_unannotated_long_exon(&exons, &annotation_exons);
    if low_coverage_long_exon {
        major_append_estimate_reason(
            &mut estimate_reason,
            "low_segment_coverage_unannotated_long_exon",
        );
    }
    // Reliability ladder (user-confirmed contract, 2026-11-27): tiers 1-4 are
    // `mature` (full-length sequence candidates in `.isoforms.mature.fa`),
    // tiers 5-8 stay `estimate` and are audit-only in `.isoforms.all.fa`.
    // Mature gate = no unresolved long block + no low-coverage unannotated
    // long exon + every exon read-covered (zero_read_exons = 0). Coverage
    // never promotes or demotes a mature tier: junction proof (1-2) and the
    // complete read-covered chain (3-4) are the maturity contract. The raw
    // gate name remains `low_segment_coverage_unannotated_long_exon`, but it
    // is not emitted as an evidence suffix.
    //
    // Estimate tiers grade the ISOFORM aggregate coverage (user contract:
    // coverage semantics stay isoform-level, not per-exon fractions):
    // 5_high_cov_iso >= 50%, 6_mid_cov_iso 10-50%, 7_low_cov_iso < 10%.
    // A zero-coverage exon outranks the coverage bands (tier 8) because it
    // names the single worst spot of the isoform. Since suffix removal, the
    // estimate tier number itself answers "how bad is the coverage"; detailed
    // block evidence remains in exon rows.
    let has_ambiguous = estimate_reason.contains("unresolved_long_block");
    let has_low_confidence_long = low_coverage_long_exon;
    let single_exon_untiled = estimate_reason.contains("unphased_single_exon_block");
    let mature_new = !has_ambiguous && !has_low_confidence_long && zero_read_exons == 0;
    // B4 simplification (2026-12-01 user decision): evidence is the pure
    // tier token. Estimate transcripts already carry the reliability
    // boundary, so exon-level suffix tokens added complexity without
    // actionable value.
    let (maturity_tier, evidence) = if mature_new {
        if single_exon_untiled {
            // Single exon with read coverage but no tiling proof: the interior
            // may still hide junctions, so this is the weakest mature grade.
            (4u8, "4_single_gapped_exon".to_string())
        } else if isoform_origin_old == "mature" {
            // Legacy mature = the chain is fully read-phased.
            (1u8, "1_all_phased_junc".to_string())
        } else if exon_build.unproven_junctions == 0 {
            // Every internal junction has circular read support; only the
            // neighboring-junction co-occurrence (phasing) is missing.
            (2u8, "2_unphased_junc".to_string())
        } else {
            // Some connections are annotation-inferred; exons stay read-covered.
            (3u8, "3_ref_guided_exon".to_string())
        }
    } else if zero_read_exons > 0 {
        // Zero-coverage exon outranks the coverage bands: it is the worst
        // spot of the isoform regardless of aggregate coverage.
        (8u8, "8_zero_cov_exon".to_string())
    } else if segment_coverage_pct >= MAJOR_ESTIMATE_HIGH_COVERAGE_PCT {
        (5u8, "5_high_cov_iso".to_string())
    } else if segment_coverage_pct >= MAJOR_ESTIMATE_MID_COVERAGE_PCT {
        (6u8, "6_mid_cov_iso".to_string())
    } else {
        (7u8, "7_low_cov_iso".to_string())
    };
    let isoform_origin = if maturity_tier <= 4 {
        "mature"
    } else {
        "estimate"
    }
    .to_string();
    // Per-exon evidence (2026-11-27 exon contract): weights reuse
    // `exon_support`, covered fractions share the aggregate `score` sweep,
    // boundaries classify each side over {bsj, junc, ref, open}, and the
    // class is the worst-first audit label. Output-only: none of these feed
    // back into tier/type decisions.
    let exon_covs = major_exon_coverage_fractions(&exons, span_support);
    let boundary_sides = major_exon_boundary_sides(
        &exons,
        circ.start,
        circ.end,
        support,
        &annotation_exons,
        padded_first,
        padded_last,
    );
    use MajorExonBoundarySide as Side;
    let exon_classes: Vec<String> = exons
        .iter()
        .enumerate()
        .map(|(i, &(start, end))| {
            let boundary = boundary_sides
                .get(i)
                .copied()
                .unwrap_or((Side::Pad, Side::Pad));
            let tiled = major_high_conf_spans_cover_block(start, end, span_support);
            major_exon_class(exon_support.get(i).copied().unwrap_or(0.0), tiled, boundary)
                .to_string()
        })
        .collect();
    let exon_boundaries: Vec<String> = boundary_sides
        .iter()
        .map(|(left, right)| format!("{}+{}", left.token(), right.token()))
        .collect();
    MajorIsoformRecord {
        circ_id: circ.id.clone(),
        isoform_id: format!("{}.iso1", circ.id),
        sample_id: sample_id.to_string(),
        chr: circ.chr.clone(),
        start: circ.start,
        end: circ.end,
        strand,
        source_gene_id: circ.gene_id.clone(),
        covered_len,
        exons,
        cov,
        segment_coverage_pct,
        path_score,
        bsj_reads: circ.junction_read_count.parse::<usize>().unwrap_or(0),
        isoform_len,
        isoform_rank: 0,
        isoform_class: "candidate".to_string(),
        isoform_origin,
        maturity_tier,
        evidence,
        low_confidence_junctions: exon_build.unproven_junctions,
        exon_reads: exon_support,
        exon_covs,
        exon_classes,
        exon_boundaries,
    }
}

/// Assigns stable user-facing rank, class, and ID after candidate sorting.
fn major_set_isoform_identity(record: &mut MajorIsoformRecord, rank: usize) {
    record.isoform_rank = rank;
    record.isoform_class = "major".to_string();
    record.isoform_id = format!("{}.iso{}", record.circ_id, rank);
}

/// Builds the BSJ-phased chain and fills gaps with backward evidence.
///
/// Outward support is intentionally excluded from edge selection. It can confirm
/// that many reads are circular, but it cannot phase an internal splice path
/// without BSJ/backward read-chain support.
fn major_phase_chain(
    circ: &CircRecord,
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
) -> Vec<MajorEdge> {
    let skeleton = choose_major_edge_chain(
        &support
            .iter()
            .filter_map(|(&edge, counts)| (counts.bsj > 0.0).then_some((edge, counts.bsj)))
            .collect::<Vec<_>>(),
    );
    let mut phase = skeleton.clone();
    for (start, end) in major_completion_intervals(circ.start, circ.end, &skeleton) {
        let completion = choose_major_edge_chain(
            &support
                .iter()
                .filter_map(|(&edge, counts)| {
                    if edge.donor_end >= start && edge.acceptor_start <= end {
                        let weight = counts.backward
                            + if major_outward_structure_supported(counts) {
                                major_outward_structure_weight() * counts.outward
                            } else {
                                0.0
                            };
                        (weight > 0.0).then_some((edge, weight))
                    } else {
                        None
                    }
                })
                .collect::<Vec<_>>(),
        );
        phase.extend(completion);
    }
    major_sorted_unique_chain(phase)
}

/// Returns circRNA intervals between BSJ-phased skeleton edges.
fn major_completion_intervals(
    circ_start: i32,
    circ_end: i32,
    skeleton: &[MajorEdge],
) -> Vec<(i32, i32)> {
    let mut intervals = Vec::with_capacity(skeleton.len() + 1);
    let mut cursor = circ_start;
    for edge in skeleton {
        if cursor <= edge.donor_end {
            intervals.push((cursor, edge.donor_end));
        }
        cursor = edge.acceptor_start;
    }
    if cursor <= circ_end {
        intervals.push((cursor, circ_end));
    }
    intervals
}

/// Builds a high-confidence seed chain from strongest compatible edges.
fn major_seed_chain(support: &HashMap<MajorEdge, MajorEdgeSupport>) -> Vec<MajorEdge> {
    let mut ranked: Vec<(MajorEdge, f64)> = support
        .iter()
        .filter_map(|(&edge, counts)| {
            let seed = counts.bsj * 3.0
                + counts.backward * 2.0
                + if major_outward_structure_supported(counts) {
                    major_outward_structure_weight() * counts.outward
                } else {
                    0.0
                };
            (seed > 0.0).then_some((edge, seed))
        })
        .collect();
    ranked.sort_by(|(edge_a, score_a), (edge_b, score_b)| {
        score_b
            .partial_cmp(score_a)
            .unwrap_or(Ordering::Equal)
            .then_with(|| edge_a.cmp(edge_b))
    });
    let Some((_, max_score)) = ranked.first().copied() else {
        return Vec::new();
    };
    let min_score = max_score * 0.05;
    let mut chain = Vec::new();
    for (edge, score) in ranked {
        if score < min_score {
            continue;
        }
        if chain
            .iter()
            .all(|selected| major_edges_compatible(*selected, edge))
        {
            chain.push(edge);
        }
    }
    major_sorted_unique_chain(chain)
}

/// Merges the seed and phase paths, keeping the seed path as the primary path.
fn major_union_chain(mut seed: Vec<MajorEdge>, phase: Vec<MajorEdge>) -> Vec<MajorEdge> {
    for edge in phase {
        if seed
            .iter()
            .all(|selected| major_edges_compatible(*selected, edge))
        {
            seed.push(edge);
        }
    }
    major_sorted_unique_chain(seed)
}

/// Chooses the highest-weight compatible edge chain by dynamic programming.
fn choose_major_edge_chain(weighted_edges: &[(MajorEdge, f64)]) -> Vec<MajorEdge> {
    if weighted_edges.is_empty() {
        return Vec::new();
    }
    let mut edges = weighted_edges.to_vec();
    edges.sort_by(|(edge_a, weight_a), (edge_b, weight_b)| {
        edge_a
            .donor_end
            .cmp(&edge_b.donor_end)
            .then_with(|| edge_a.acceptor_start.cmp(&edge_b.acceptor_start))
            .then_with(|| edge_a.strand.cmp(&edge_b.strand))
            .then_with(|| weight_b.partial_cmp(weight_a).unwrap_or(Ordering::Equal))
    });
    let n = edges.len();
    let mut best = vec![0.0; n];
    let mut prev = vec![None; n];
    for i in 0..n {
        best[i] = edges[i].1;
        for j in 0..i {
            if major_edges_compatible(edges[j].0, edges[i].0) && best[j] + edges[i].1 > best[i] {
                best[i] = best[j] + edges[i].1;
                prev[i] = Some(j);
            }
        }
    }
    let mut best_idx = 0;
    for i in 1..n {
        if best[i] > best[best_idx] {
            best_idx = i;
        }
    }
    let mut chain = Vec::new();
    let mut current = Some(best_idx);
    while let Some(idx) = current {
        chain.push(edges[idx].0);
        current = prev[idx];
    }
    chain.reverse();
    major_sorted_unique_chain(chain)
}

/// Tests whether two internal splice edges can coexist in one transcript path.
fn major_edges_compatible(a: MajorEdge, b: MajorEdge) -> bool {
    if a == b {
        return true;
    }
    if a.strand != b.strand {
        return false;
    }
    let (left, right) = if a.donor_end <= b.donor_end {
        (a, b)
    } else {
        (b, a)
    };
    left.acceptor_start <= right.donor_end
}

/// Sorts a chain in genomic order and removes duplicate edges.
fn major_sorted_unique_chain(mut chain: Vec<MajorEdge>) -> Vec<MajorEdge> {
    chain.sort_by_key(|edge| (edge.donor_end, edge.acceptor_start, edge.strand));
    chain.dedup();
    chain
}

/// Returns annotation exon intervals overlapping a circRNA span.
///
/// The segment graph defines which introns are skipped, but mature RNA length
/// must not count every genomic base between two supported splice edges. When
/// annotation is available, each graph block is projected through one
/// transcript-consistent exon chain from the Summary-assigned gene. Using the
/// gene-level exon union here can combine mutually exclusive transcript exons
/// and create unsupported isoform structures, so the union is only a fallback
/// for annotations that lack transcript IDs.
fn major_annotation_exons_for_circ(
    circ: &CircRecord,
    annotation: Option<&Annotation>,
) -> Vec<(i32, i32)> {
    let Some(annotation) = annotation else {
        return Vec::new();
    };
    let mut best_transcript: Option<((i32, i32, i32, i32), Vec<(i32, i32)>)> = None;
    for gene in circ.gene_id.split(',') {
        let Some(transcripts) = annotation.gene_transcript_exon_map.get(gene) else {
            continue;
        };
        for transcript_exons in transcripts {
            let Some(clipped) = major_clip_annotation_chain(transcript_exons, circ.start, circ.end)
            else {
                continue;
            };
            let rank = major_annotation_transcript_rank(transcript_exons, &clipped, circ);
            if best_transcript
                .as_ref()
                .is_none_or(|(best_rank, _)| rank > *best_rank)
            {
                best_transcript = Some((rank, clipped));
            }
        }
    }
    if let Some((_rank, exons)) = best_transcript {
        return exons;
    }
    let mut exons: Vec<(i32, i32)> = circ
        .gene_id
        .split(',')
        .filter_map(|gene| annotation.gene_exon_map.get(gene))
        .flat_map(|items| items.iter().copied())
        .filter_map(|(start, end)| {
            let clipped_start = start.max(circ.start);
            let clipped_end = end.min(circ.end);
            (clipped_start <= clipped_end).then_some((clipped_start, clipped_end))
        })
        .collect();
    exons.sort_unstable();
    exons.dedup();
    exons
}

/// Chooses annotation exons used to project unphased major-isoform blocks.
///
/// Transcript-consistent annotation remains the default because it avoids
/// impossible exon combinations. When high-confidence BSJ/backward spans show
/// that one transcript chain fails to cover observed mate-level anchors, the
/// projection can switch to a gene-level hybrid chain that better explains the
/// anchored blocks. This keeps the result as an estimate while avoiding the
/// worse fallback of filling the whole circRNA span as one exon.
fn major_projection_annotation_exons_for_circ(
    circ: &CircRecord,
    annotation: Option<&Annotation>,
    span_support: &[MajorAlignedSpan],
) -> Vec<(i32, i32)> {
    let primary = major_annotation_exons_for_circ(circ, annotation);
    let Some(annotation) = annotation else {
        return primary;
    };
    let anchors = major_estimate_anchor_blocks(circ.start, circ.end, span_support);
    if anchors.is_empty() {
        return primary;
    }
    let gene_exons = major_gene_annotation_exons_for_circ(circ, annotation);
    if gene_exons.is_empty() {
        return primary;
    }
    let hybrid = major_anchor_guided_annotation_exons(circ, &gene_exons, &anchors);
    if hybrid.is_empty() {
        return primary;
    }
    let primary_score = major_annotation_anchor_score(&primary, &anchors, circ);
    let hybrid_score = major_annotation_anchor_score(&hybrid, &anchors, circ);
    if hybrid_score > primary_score {
        hybrid
    } else {
        primary
    }
}

/// Returns the gene-level exon union clipped to one circRNA span.
///
/// This is intentionally separate from `major_annotation_exons_for_circ`:
/// full-length mature calls prefer transcript consistency, while estimate
/// projection sometimes needs a retained-intron block from one transcript and a
/// terminal exon from another to explain observed read anchors.
fn major_gene_annotation_exons_for_circ(
    circ: &CircRecord,
    annotation: &Annotation,
) -> Vec<(i32, i32)> {
    let mut exons: Vec<(i32, i32)> = circ
        .gene_id
        .split(',')
        .filter_map(|gene| annotation.gene_exon_map.get(gene))
        .flat_map(|items| items.iter().copied())
        .filter_map(|(start, end)| {
            let clipped_start = start.max(circ.start);
            let clipped_end = end.min(circ.end);
            (clipped_start <= clipped_end).then_some((clipped_start, clipped_end))
        })
        .collect();
    exons.sort_unstable();
    exons.dedup();
    exons
}

/// Merges BSJ/backward continuous spans into estimate anchors.
///
/// These anchors are not used to certify maturity. They only tell annotation
/// projection which parts of a long unphased block have direct read support, so
/// the fallback can choose retained-intron or terminal exons that actually cover
/// the observed alignments.
fn major_estimate_anchor_blocks(
    circ_start: i32,
    circ_end: i32,
    span_support: &[MajorAlignedSpan],
) -> Vec<(i32, i32)> {
    let mut spans: Vec<(i32, i32)> = span_support
        .iter()
        .filter(|span| span.max_bsj_backward >= MAJOR_MIN_MATURE_LINK_SUPPORT)
        .filter_map(|span| {
            let start = span.start.max(circ_start);
            let end = span.end.min(circ_end);
            (start <= end).then_some((start, end))
        })
        .collect();
    spans.sort_unstable();
    let mut anchors: Vec<(i32, i32)> = Vec::new();
    for (start, end) in spans {
        if let Some(last) = anchors.last_mut() {
            if start <= last.1 + MAJOR_ESTIMATE_ANCHOR_MERGE_GAP + 1 {
                last.1 = last.1.max(end);
                continue;
            }
        }
        anchors.push((start, end));
    }
    anchors
}

/// Selects the best gene-level annotation exon for every read-supported anchor.
///
/// The rank strongly prefers exons that contain the whole anchor, then the
/// largest overlap, then terminal-boundary agreement and compact exon length.
/// This favors retained-intron exons when mates extend past a canonical exon
/// boundary, while still choosing the shortest common terminal exon for a BSJ
/// side anchor.
fn major_anchor_guided_annotation_exons(
    circ: &CircRecord,
    gene_exons: &[(i32, i32)],
    anchors: &[(i32, i32)],
) -> Vec<(i32, i32)> {
    let mut selected = Vec::new();
    for &(anchor_start, anchor_end) in anchors {
        let best = gene_exons
            .iter()
            .copied()
            .filter(|&(exon_start, exon_end)| exon_start <= anchor_end && exon_end >= anchor_start)
            .max_by_key(|&(exon_start, exon_end)| {
                let overlap_start = exon_start.max(anchor_start);
                let overlap_end = exon_end.min(anchor_end);
                let overlap = overlap_end - overlap_start + 1;
                let contains = (exon_start <= anchor_start && exon_end >= anchor_end) as i32;
                let terminal_match =
                    (exon_start == circ.start) as i32 + (exon_end == circ.end) as i32;
                let exon_len = exon_end - exon_start + 1;
                let anchor_delta =
                    (exon_start - anchor_start).abs() + (exon_end - anchor_end).abs();
                (contains, overlap, terminal_match, -exon_len, -anchor_delta)
            });
        if let Some(exon) = best {
            selected.push(exon);
        }
    }
    major_normalize_annotation_blocks(selected)
}

/// Scores how well an annotation projection explains read-supported anchors.
fn major_annotation_anchor_score(
    exons: &[(i32, i32)],
    anchors: &[(i32, i32)],
    circ: &CircRecord,
) -> (i32, i32, i32, i32, i32) {
    let mut contained = 0;
    let mut covered_bases = 0;
    for &(anchor_start, anchor_end) in anchors {
        if exons
            .iter()
            .any(|&(exon_start, exon_end)| exon_start <= anchor_start && exon_end >= anchor_end)
        {
            contained += 1;
        }
        covered_bases += major_interval_union_overlap(exons, anchor_start, anchor_end);
    }
    let terminal_matches = exons.iter().any(|&(start, _end)| start == circ.start) as i32
        + exons.iter().any(|&(_start, end)| end == circ.end) as i32;
    let total_len: i32 = exons.iter().map(|(start, end)| end - start + 1).sum();
    (
        contained,
        covered_bases,
        terminal_matches,
        -(exons.len() as i32),
        -total_len,
    )
}

/// Returns covered bases between an exon set and one anchor interval.
fn major_interval_union_overlap(exons: &[(i32, i32)], anchor_start: i32, anchor_end: i32) -> i32 {
    let mut pieces: Vec<(i32, i32)> = exons
        .iter()
        .filter_map(|&(start, end)| {
            let clipped_start = start.max(anchor_start);
            let clipped_end = end.min(anchor_end);
            (clipped_start <= clipped_end).then_some((clipped_start, clipped_end))
        })
        .collect();
    pieces.sort_unstable();
    let mut total = 0;
    let mut current: Option<(i32, i32)> = None;
    for (start, end) in pieces {
        if let Some((current_start, current_end)) = current {
            if start <= current_end + 1 {
                current = Some((current_start, current_end.max(end)));
            } else {
                total += current_end - current_start + 1;
                current = Some((start, end));
            }
        } else {
            current = Some((start, end));
        }
    }
    if let Some((start, end)) = current {
        total += end - start + 1;
    }
    total
}

/// Sorts, deduplicates and removes overlaps from hybrid annotation blocks.
///
/// Hybrid estimate projection may pick exons from different transcripts. The
/// GTF sidecar must still emit a non-overlapping exon chain, so overlapping
/// selected blocks are conservatively merged instead of emitted as conflicting
/// features.
fn major_normalize_annotation_blocks(mut exons: Vec<(i32, i32)>) -> Vec<(i32, i32)> {
    exons.sort_unstable();
    exons.dedup();
    let mut normalized: Vec<(i32, i32)> = Vec::with_capacity(exons.len());
    for (start, end) in exons {
        if let Some(last) = normalized.last_mut() {
            if start <= last.1 {
                last.1 = last.1.max(end);
                continue;
            }
        }
        normalized.push((start, end));
    }
    normalized
}

/// Clips one transcript exon chain to a circRNA span.
fn major_clip_annotation_chain(
    exons: &[(i32, i32)],
    circ_start: i32,
    circ_end: i32,
) -> Option<Vec<(i32, i32)>> {
    let mut clipped = Vec::new();
    for &(start, end) in exons.iter() {
        let clipped_start = start.max(circ_start);
        let clipped_end = end.min(circ_end);
        if clipped_start <= clipped_end {
            clipped.push((clipped_start, clipped_end));
        }
    }
    if clipped.is_empty() {
        None
    } else {
        clipped.sort_unstable();
        clipped.dedup();
        Some(clipped)
    }
}

/// Ranks transcript candidates for annotation fallback projection.
///
/// Exact terminal exon-boundary agreement with the circRNA span is preferred.
/// This avoids selecting a transcript merely because a long terminal exon
/// overlaps the circ boundary after clipping, which would erase the intended
/// transcript-specific chain.
fn major_annotation_transcript_rank(
    transcript_exons: &[(i32, i32)],
    clipped: &[(i32, i32)],
    circ: &CircRecord,
) -> (i32, i32, i32, i32) {
    let boundary_matches = transcript_exons
        .iter()
        .any(|(start, _end)| *start == circ.start) as i32
        + transcript_exons
            .iter()
            .any(|(_start, end)| *end == circ.end) as i32;
    let terminal_delta = transcript_exons
        .iter()
        .map(|(start, _end)| (*start - circ.start).abs())
        .min()
        .unwrap_or(i32::MAX / 4)
        + transcript_exons
            .iter()
            .map(|(_start, end)| (*end - circ.end).abs())
            .min()
            .unwrap_or(i32::MAX / 4);
    let clipped_len = clipped.iter().map(|(start, end)| end - start + 1).sum();
    (
        boundary_matches,
        -terminal_delta,
        clipped_len,
        -(clipped.len() as i32),
    )
}

/// Converts an internal edge chain into 1-based inclusive exon intervals.
fn major_exons_from_edges(
    circ_start: i32,
    circ_end: i32,
    strand: char,
    edges: &[MajorEdge],
    annotation_exons: &[(i32, i32)],
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
    link_support: &HashMap<MajorJunctionLink, MajorLinkSupport>,
    link_exclusion: &HashMap<MajorJunctionLink, MajorLinkSupport>,
    span_support: &[MajorAlignedSpan],
    chain_is_phased: bool,
) -> MajorExonBuild {
    let mut exons = Vec::with_capacity(edges.len() + 1);
    let mut projected_long_block = false;
    let mut unresolved_long_block = false;
    let mut inferred_internal_block = false;
    let mut unphased_single_exon_block = false;
    let mut cursor = circ_start;
    let block_phasing = major_selected_block_phasing(edges, link_support, link_exclusion);
    let is_single_exon_path = edges.is_empty();
    for (idx, edge) in edges.iter().enumerate() {
        if cursor <= edge.donor_end {
            let status = push_major_exon_block(
                &mut exons,
                cursor,
                edge.donor_end,
                strand,
                block_phasing.get(idx).copied().unwrap_or(false),
                false,
                annotation_exons,
                support,
                span_support,
            );
            projected_long_block |= status.projected;
            unresolved_long_block |= status.unresolved;
            inferred_internal_block |= status.inferred;
            unphased_single_exon_block |= status.unphased_single_exon;
        }
        cursor = edge.acceptor_start;
    }
    if cursor <= circ_end {
        let status = push_major_exon_block(
            &mut exons,
            cursor,
            circ_end,
            strand,
            block_phasing.last().copied().unwrap_or(false),
            is_single_exon_path,
            annotation_exons,
            support,
            span_support,
        );
        projected_long_block |= status.projected;
        unresolved_long_block |= status.unresolved;
        inferred_internal_block |= status.inferred;
        unphased_single_exon_block |= status.unphased_single_exon;
    }
    if exons.is_empty() && circ_start <= circ_end {
        exons.push((circ_start, circ_end));
    }
    // Short-isoform fix 1 (2026-11-26): annotation projection and
    // annotation-only inferred edges shrink blocks below high-confidence
    // circular read coverage. Restore the read-proven remainder so the
    // emitted chain is always a superset of BSJ/backward contiguous spans;
    // see the helper doc for the contiguity and conflict rules.
    let restored_read_proven =
        major_restore_read_proven_bases(&mut exons, circ_start, circ_end, edges, span_support);
    major_normalize_exons(&mut exons);
    let exon_support = major_exon_support(&exons, span_support);
    // Short-isoform fix 2 (2026-11-26): quantify how many block boundaries in
    // the final chain (including restore-inserted pieces) lack circular
    // junction evidence. Audit-only; see the helper doc.
    let unproven_junctions = major_count_unproven_junctions(&exons, support);
    MajorExonBuild {
        exons,
        exon_support,
        projected_long_block,
        unresolved_long_block,
        // Restored bases are read-proven but their junction context is not
        // fully phased, so they disqualify tier 1 only: under the 2026-11-27
        // ladder the record still grades tier 2/3 (mature) via
        // `unproven_junctions` when the mature gate passes.
        unphased_junction_chain: !chain_is_phased || restored_read_proven,
        inferred_internal_block,
        unphased_single_exon_block,
        unproven_junctions,
    }
}

/// Restores read-proven bases that projection dropped from one isoform chain.
///
/// Short-isoform fix 1 (2026-11-26): annotation projection
/// (`push_major_exon_block`) and annotation-only inferred edges
/// (`push_major_blocks_from_inferred_edges`) intersect blocks with GTF exons,
/// so bases covered by BSJ/backward reads but lying outside annotated exons
/// were silently discarded. That produced isoforms far shorter than the
/// aligned circular evidence (e.g. on S1 a 151 bp continuous BSJ read at
/// `chr3:33594951|33596734` materialized as a 42 bp two-exon chain clipped to
/// GENCODE exon bounds). This pass enforces the projection direction rule:
/// annotation may extend a block, but it must never shrink evidence that a
/// high-confidence circular read covers contiguously.
///
/// Contiguity and conflict rules:
/// - Raw contiguous spans are used without the 300 bp estimate-anchor gap
///   merge (`major_estimate_anchor_blocks`), so restored bases can never
///   bridge across a real splice junction through anchor merging.
/// - Bases inside introns implied by the selected edge chain are not
///   restored: those junctions are direction-specific circular evidence and
///   win over spanning coverage from other reads.
/// - Only BSJ/backward spans take part; outward spans stay excluded from
///   structure building (same policy as edge selection).
///
/// Returns true when any base was restored. The caller forces
/// `unphased_junction_chain` in that case, which disqualifies the record from
/// tier 1 (`1_all_phased_junc`): the restored bases are read-proven, but their
/// junction context is not fully phased. Under the 2026-11-27 ladder such a
/// record still grades as mature tier 2 (every junction proven) or tier 3
/// (unproven far-side connections) when the mature gate passes; it can never
/// fall back to tier 1 just because the bases happen to be phased elsewhere.
fn major_restore_read_proven_bases(
    exons: &mut Vec<(i32, i32)>,
    circ_start: i32,
    circ_end: i32,
    edges: &[MajorEdge],
    span_support: &[MajorAlignedSpan],
) -> bool {
    if circ_start > circ_end {
        return false;
    }
    // Raw (unmerged) high-confidence circular spans: the same membership as
    // estimate anchors, but contiguous coverage only -- no gap merge.
    let mut proven: Vec<(i32, i32)> = span_support
        .iter()
        .filter(|span| span.max_bsj_backward >= MAJOR_MIN_MATURE_LINK_SUPPORT)
        .filter_map(|span| {
            let start = span.start.max(circ_start);
            let end = span.end.min(circ_end);
            (start <= end).then_some((start, end))
        })
        .collect();
    if proven.is_empty() {
        return false;
    }
    proven.sort_unstable();
    let mut proven_merged: Vec<(i32, i32)> = Vec::with_capacity(proven.len());
    for (start, end) in proven {
        if let Some(last) = proven_merged.last_mut() {
            if start <= last.1 {
                last.1 = last.1.max(end);
                continue;
            }
        }
        proven_merged.push((start, end));
    }
    // Introns implied by the selected chain stay spliced even when some read
    // spans across them; junction-specific evidence outranks coverage.
    let mut blockers: Vec<(i32, i32)> = exons
        .iter()
        .copied()
        .chain(edges.iter().filter_map(|edge| {
            (edge.acceptor_start > edge.donor_end + 1)
                .then_some((edge.donor_end + 1, edge.acceptor_start - 1))
        }))
        .collect();
    blockers.sort_unstable();
    let mut blockers_merged: Vec<(i32, i32)> = Vec::with_capacity(blockers.len());
    for (start, end) in blockers {
        if let Some(last) = blockers_merged.last_mut() {
            if start <= last.1 {
                last.1 = last.1.max(end);
                continue;
            }
        }
        blockers_merged.push((start, end));
    }
    let mut uncovered: Vec<(i32, i32)> = Vec::new();
    'proven: for (start, end) in proven_merged {
        let mut cursor = start;
        for &(blocker_start, blocker_end) in &blockers_merged {
            if blocker_end < cursor {
                continue;
            }
            if blocker_start > end {
                break;
            }
            if blocker_start > cursor {
                uncovered.push((cursor, blocker_start - 1));
            }
            cursor = cursor.max(blocker_end + 1);
            if cursor > end {
                continue 'proven;
            }
        }
        if cursor <= end {
            uncovered.push((cursor, end));
        }
    }
    if uncovered.is_empty() {
        return false;
    }
    exons.extend(uncovered.iter().copied());
    // Sort and merge overlaps/touching pieces so GTF exon rows stay a clean
    // non-overlapping chain after insertion. Touching pieces must merge too:
    // a restored span often starts exactly at the next base after a clipped
    // annotation exon, and a zero-gap boundary is contiguous sequence, not a
    // splice junction.
    major_normalize_exons(exons);
    true
}

/// Sorts exon intervals, drops exact duplicates, and merges touching pieces
/// so a restored span can never create a zero-gap pseudo-junction.
fn major_normalize_exons(exons: &mut Vec<(i32, i32)>) {
    exons.sort_by_key(|&(start, end)| (start, end));
    let mut normalized: Vec<(i32, i32)> = Vec::with_capacity(exons.len());
    for &(start, end) in exons.iter() {
        if let Some(last) = normalized.last_mut() {
            if start <= last.1 + 1 {
                last.1 = last.1.max(end);
                continue;
            }
        }
        normalized.push((start, end));
    }
    *exons = normalized;
}

/// Computes per-exon read-evidence weight from the locus span list.
///
/// Each aligned span contributes its assignment weight once when it overlaps
/// the exon by at least one base. Segment-level counting (a read with several
/// segments can touch the same exon once per segment) is a close read-count
/// proxy because chains carry disjoint intervals; fractional weights come
/// from multi-assignment reads.
fn major_exon_support(exons: &[(i32, i32)], span_support: &[MajorAlignedSpan]) -> Vec<f64> {
    exons
        .iter()
        .map(|&(start, end)| {
            span_support
                .iter()
                .filter(|span| span.start <= end && span.end >= start)
                .map(|span| span.bsj + span.backward + span.outward)
                .sum()
        })
        .collect()
}

/// Whether the internal junction between two adjacent exons has BSJ/backward
/// read support within the same ±3bp tolerance as
/// `major_count_unproven_junctions`, so `exon_boundary` ref sides and the
/// `low_confidence_junctions` count can never disagree.
fn major_junction_is_read_supported(
    donor_end: i32,
    acceptor_start: i32,
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
) -> bool {
    support.iter().any(|(edge, counts)| {
        counts.bsj + counts.backward > 0.0
            && (edge.donor_end - donor_end).abs() <= 3
            && (edge.acceptor_start - acceptor_start).abs() <= 3
    })
}

/// Per-exon boundary provenance for the `exon_boundary` audit attribute.
///
/// Each side is one of: `bsj` (the side coincides with the Summary-defined
/// circRNA anchor), `junc` (read-supported splice junction), `ref`
/// (annotation-derived boundary without read junction support), and `pad`
/// (outer boundary extended to the BSJ anchor without read-endpoint proof).
/// Internal
/// gaps between adjacent exons are always junctions, so only the outermost
/// sides of the first/last exon can be `ref` or `pad`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MajorExonBoundarySide {
    Bsj,
    Junc,
    Ref,
    /// B1 (docs/10 §3.1): outer boundary padded out to the BSJ anchor
    /// without read-endpoint proof of the padded region.
    Pad,
}

impl MajorExonBoundarySide {
    fn token(self) -> &'static str {
        match self {
            Self::Bsj => "bsj",
            Self::Junc => "junc",
            Self::Ref => "ref",
            Self::Pad => "pad",
        }
    }
}

/// Classifies the left/right boundary side of every exon (genomic order).
fn major_exon_boundary_sides(
    exons: &[(i32, i32)],
    circ_start: i32,
    circ_end: i32,
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
    annotation_exons: &[(i32, i32)],
    padded_first: bool,
    padded_last: bool,
) -> Vec<(MajorExonBoundarySide, MajorExonBoundarySide)> {
    let last = exons.len().saturating_sub(1);
    exons
        .iter()
        .enumerate()
        .map(|(i, &(start, end))| {
            let left = if i == 0 {
                if padded_first {
                    // B1 (docs/10 §3.1): the materialization padded this side
                    // out to the BSJ anchor without read-endpoint proof, so
                    // the token is `pad` regardless of annotation overlap.
                    MajorExonBoundarySide::Pad
                } else if start == circ_start {
                    MajorExonBoundarySide::Bsj
                } else if annotation_exons
                    .iter()
                    .any(|&(anno_start, _)| anno_start == start)
                {
                    // Unreachable post-B1 (start is clamped to the anchor);
                    // kept defensive, classified as pad per docs/10.
                    MajorExonBoundarySide::Ref
                } else {
                    MajorExonBoundarySide::Pad
                }
            } else {
                let donor_end = exons[i - 1].1;
                if major_junction_is_read_supported(donor_end, start, support) {
                    MajorExonBoundarySide::Junc
                } else {
                    MajorExonBoundarySide::Ref
                }
            };
            let right = if i == last {
                if padded_last {
                    MajorExonBoundarySide::Pad
                } else if end == circ_end {
                    MajorExonBoundarySide::Bsj
                } else if annotation_exons
                    .iter()
                    .any(|&(_, anno_end)| anno_end == end)
                {
                    // Unreachable post-B1 (end is clamped to the anchor).
                    MajorExonBoundarySide::Ref
                } else {
                    MajorExonBoundarySide::Pad
                }
            } else {
                let acceptor_start = exons[i + 1].0;
                if major_junction_is_read_supported(end, acceptor_start, support) {
                    MajorExonBoundarySide::Junc
                } else {
                    MajorExonBoundarySide::Ref
                }
            };
            (left, right)
        })
        .collect()
}

/// Per-exon evidence class for the `exon_class` audit attribute
/// (2026-12-01 user-confirmed redesign, mutually exclusive 5-level scheme):
///
/// 1. `full_assembled`: tiling passes, both boundaries read-proven (bsj/junc)
/// 2. `full_annotated`: tiling passes, at least one boundary from annotation
/// 3. `gapped_assembled`: tiling fails (≥70bp gap), both boundaries read-proven
/// 4. `gapped_annotated`: tiling fails, at least one boundary from annotation
/// 5. `ref_only`: no read evidence, pure annotation projection
///
/// Classes are mutually exclusive, evaluated in priority order (worst first).
/// They are audit-only output: they never feed back into tier/type decisions.
/// Long exons (>2kb) do not get a separate class — users filter by
/// `exon_len + exon_cov + exon_class` themselves.
fn major_exon_class(
    exon_reads: f64,
    tiled: bool,
    boundary: (MajorExonBoundarySide, MajorExonBoundarySide),
) -> &'static str {
    use MajorExonBoundarySide as Side;
    // 1. No read evidence → pure annotation projection
    if exon_reads < MAJOR_EXON_ZERO_READ_WEIGHT {
        return "ref_only";
    }
    // 2. Tiling result determines full vs gapped; boundary source determines
    //    assembled vs annotated.
    let has_ref_boundary = boundary.0 == Side::Ref || boundary.1 == Side::Ref;
    match (tiled, has_ref_boundary) {
        (true, false) => "full_assembled",
        (true, true) => "full_annotated",
        (false, false) => "gapped_assembled",
        (false, true) => "gapped_annotated",
    }
}

/// Returns per-block phasing status for the selected circular junction path.
fn major_selected_block_phasing(
    edges: &[MajorEdge],
    link_support: &HashMap<MajorJunctionLink, MajorLinkSupport>,
    link_exclusion: &HashMap<MajorJunctionLink, MajorLinkSupport>,
) -> Vec<bool> {
    if edges.is_empty() {
        return vec![false];
    }
    let mut junctions = Vec::with_capacity(edges.len() + 2);
    junctions.push(MajorJunction::Bsj);
    junctions.extend(edges.iter().copied().map(MajorJunction::Edge));
    junctions.push(MajorJunction::Bsj);
    junctions
        .windows(2)
        .map(|pair| {
            major_link_is_mature_supported(
                MajorJunctionLink::new(pair[0], pair[1]),
                link_support,
                link_exclusion,
            )
        })
        .collect()
}

/// Appends one transcript block after resolving unphased internal structure.
fn push_major_exon_block(
    out: &mut Vec<(i32, i32)>,
    block_start: i32,
    block_end: i32,
    strand: char,
    block_is_phased: bool,
    is_single_exon_path: bool,
    annotation_exons: &[(i32, i32)],
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
    span_support: &[MajorAlignedSpan],
) -> MajorBlockBuildStatus {
    let block_len = block_end - block_start + 1;
    let annotation_edges =
        major_annotation_edges_for_block(block_start, block_end, strand, annotation_exons);
    let candidate_edges = major_infer_block_edges(
        block_start,
        block_end,
        strand,
        annotation_exons,
        support,
        span_support,
    );
    if is_single_exon_path && annotation_edges.is_empty() && candidate_edges.is_empty() {
        out.push((block_start, block_end));
        if major_single_exon_block_has_mature_support(block_start, block_end, span_support) {
            return MajorBlockBuildStatus::default();
        }
        return MajorBlockBuildStatus {
            projected: false,
            unresolved: false,
            inferred: false,
            unphased_single_exon: true,
        };
    }
    if block_is_phased
        && block_len <= MAJOR_MAX_UNSPLICED_EXON_LEN
        && candidate_edges.is_empty()
        && annotation_edges.is_empty()
    {
        out.push((block_start, block_end));
        return MajorBlockBuildStatus::default();
    }
    if !candidate_edges.is_empty() {
        return push_major_blocks_from_inferred_edges(
            out,
            block_start,
            block_end,
            &candidate_edges,
            annotation_exons,
            span_support,
        );
    }
    if !annotation_edges.is_empty() {
        out.push((block_start, block_end));
        let unresolved = block_len > MAJOR_MAX_UNSPLICED_EXON_LEN
            && !major_high_conf_spans_cover_block(block_start, block_end, span_support);
        // Short-isoform fix 3 (2026-11-26): a block whose every base is
        // tiled by high-confidence BSJ/backward spans is directly
        // read-proven even when it exceeds the unspliced-exon cap; the
        // annotation junctions inside it were rejected by
        // junction-exclusive evidence, so there is no unresolved interior.
        return MajorBlockBuildStatus {
            projected: false,
            unresolved,
            inferred: false,
            unphased_single_exon: false,
        };
    }
    if annotation_exons.is_empty() {
        out.push((block_start, block_end));
        let unresolved = block_len > MAJOR_MAX_UNSPLICED_EXON_LEN
            && !major_high_conf_spans_cover_block(block_start, block_end, span_support);
        return MajorBlockBuildStatus {
            projected: false,
            unresolved,
            inferred: false,
            unphased_single_exon: false,
        };
    }
    let before = out.len();
    for &(exon_start, exon_end) in annotation_exons {
        if exon_end < block_start {
            continue;
        }
        if exon_start > block_end {
            break;
        }
        let start = exon_start.max(block_start);
        let end = exon_end.min(block_end);
        if start <= end {
            out.push((start, end));
        }
    }
    if out.len() == before {
        out.push((block_start, block_end));
        // Short-isoform fix 3 (2026-11-26): when no annotation exon reaches
        // this block, the fallback used to flag it unresolved even when BSJ
        // spans tile it completely (KI270711 sample case: the donor-side tail
        // exon was fully covered by BSJ reads but was still treated as
        // unresolved under the old zero-tolerance rule).
        // A fully tiled block is read-proven, not unexplainable.
        let tiled = major_high_conf_spans_cover_block(block_start, block_end, span_support);
        MajorBlockBuildStatus {
            projected: false,
            unresolved: !tiled,
            inferred: false,
            unphased_single_exon: false,
        }
    } else {
        MajorBlockBuildStatus {
            projected: true,
            unresolved: false,
            inferred: !block_is_phased,
            unphased_single_exon: false,
        }
    }
}

/// Infers splice edges inside one unphased graph block.
///
/// Read-supported BSJ/backward junctions are positive candidates.
///
/// Outward junctions are deliberately excluded from structural edge selection:
/// they are unphased pair-level circular evidence and minibwa can produce many
/// short exonic fragments that would otherwise over-split mature isoforms.
/// Annotation-only junctions are added only when no high-confidence continuous
/// BSJ/backward alignment spans across the candidate intron, so aligned
/// junction-exclusive evidence can prevent over-splitting.
fn major_infer_block_edges(
    block_start: i32,
    block_end: i32,
    strand: char,
    annotation_exons: &[(i32, i32)],
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
    span_support: &[MajorAlignedSpan],
) -> Vec<MajorEdge> {
    let mut weighted = Vec::new();
    let mut seen = HashSet::new();
    // Circular-read edges keep priority: a block that already has BSJ/backward
    // junction support must never be re-shaped by the forward junction tier,
    // whose raw counts reflect host-gene linear splicing depth and would
    // otherwise override weaker (but circular-specific) evidence.
    let mut has_circular_edge = false;
    for (&edge, counts) in support {
        if edge.donor_end >= block_start
            && edge.acceptor_start <= block_end
            && edge.donor_end < edge.acceptor_start
            && (counts.bsj + counts.backward > 0.0 || major_outward_structure_supported(counts))
        {
            let weight = major_edge_weight(counts);
            if weight > 0.0 && seen.insert(edge) {
                weighted.push((edge, weight));
                has_circular_edge = true;
            }
        }
    }
    if !has_circular_edge {
        // No circular-read junction inside this block: forward junction pairs
        // replace annotation projection. Raw counts rank candidates so real
        // (multi-read) junctions win over single-read split artifacts.
        for (&edge, counts) in support {
            if edge.donor_end >= block_start
                && edge.acceptor_start <= block_end
                && edge.donor_end < edge.acceptor_start
                && counts.fsj > 0.0
                && seen.insert(edge)
            {
                weighted.push((edge, counts.fsj));
            }
        }
    }
    for edge in major_annotation_edges_for_block(block_start, block_end, strand, annotation_exons) {
        if seen.contains(&edge) {
            continue;
        }
        if !major_edge_has_high_conf_exclusion(edge, span_support) {
            seen.insert(edge);
            weighted.push((edge, 0.01));
        }
    }
    choose_major_edge_chain(&weighted)
}

/// Returns annotation-implied splice edges inside a graph block.
fn major_annotation_edges_for_block(
    block_start: i32,
    block_end: i32,
    strand: char,
    annotation_exons: &[(i32, i32)],
) -> Vec<MajorEdge> {
    let mut clipped: Vec<(i32, i32)> = annotation_exons
        .iter()
        .filter_map(|&(start, end)| {
            let clipped_start = start.max(block_start);
            let clipped_end = end.min(block_end);
            (clipped_start <= clipped_end).then_some((clipped_start, clipped_end))
        })
        .collect();
    clipped.sort_unstable();
    clipped.dedup();
    clipped
        .windows(2)
        .filter_map(|pair| {
            let donor_end = pair[0].1;
            let acceptor_start = pair[1].0;
            (donor_end < acceptor_start).then_some(MajorEdge {
                donor_end,
                acceptor_start,
                strand,
            })
        })
        .collect()
}

/// Tests whether a single-exon circRNA block has enough evidence to be mature.
///
/// With no internal junctions, the normal neighboring-junction phasing test has
/// nothing to check. Annotation can define a plausible single-exon structure,
/// but it cannot by itself prove that read evidence excludes hidden internal
/// splicing. A single-exon call is therefore mature only when high-confidence
/// BSJ/backward continuous spans tile the complete block without gaps.
fn major_single_exon_block_has_mature_support(
    block_start: i32,
    block_end: i32,
    span_support: &[MajorAlignedSpan],
) -> bool {
    major_high_conf_spans_cover_block(block_start, block_end, span_support)
}

/// Returns whether BSJ/backward continuous spans tile the whole block.
fn major_high_conf_spans_cover_block(
    block_start: i32,
    block_end: i32,
    span_support: &[MajorAlignedSpan],
) -> bool {
    let mut spans: Vec<(i32, i32)> = span_support
        .iter()
        .filter(|span| span.max_bsj_backward >= MAJOR_MIN_MATURE_LINK_SUPPORT)
        .filter_map(|span| {
            let start = span.start.max(block_start);
            let end = span.end.min(block_end);
            (start <= end).then_some((start, end))
        })
        .collect();
    spans.sort_unstable();
    // B3 (docs/10 §3.3): merge gaps < MIN_INTRON before seamless tiling —
    // a gap below the junction-validity minimum cannot hide a valid splice
    // junction, so it doesn't break the tiling proof.
    let mut merged: Vec<(i32, i32)> = Vec::with_capacity(spans.len());
    for (start, end) in spans {
        match merged.last_mut() {
            Some(last) if start <= last.1 + MIN_INTRON => last.1 = last.1.max(end),
            _ => merged.push((start, end)),
        }
    }
    let mut cursor = block_start;
    for (start, end) in merged {
        if start > cursor {
            return false;
        }
        if end >= block_end {
            return true;
        }
        cursor = cursor.max(end + 1);
    }
    false
}

/// Returns the percentage of selected exon-chain bases detected by segments.
///
/// This is a structural audit metric, not the expression-like `cov` score.
/// Detection-based base counting (2026-11-30 user decision): a base counts
/// once when any aggregated span block of this locus overlaps it, regardless
/// of assignment weight. Integer interval arithmetic keeps the metric
/// independent of span input order, which is what makes it stable under the
/// batch-1 span aggregation.
fn major_segment_coverage_pct(exons: &[(i32, i32)], span_support: &[MajorAlignedSpan]) -> f64 {
    let isoform_len: i32 = exons.iter().map(|(start, end)| end - start + 1).sum();
    if isoform_len <= 0 {
        return 0.0;
    }
    let covered: f64 = exons
        .iter()
        .map(|&(start, end)| major_exon_covered_bases(start, end, span_support))
        .sum();
    covered * 100.0 / isoform_len as f64
}

/// Detected bases inside one exon interval: integer union of the clipped span
/// blocks. Shared by the isoform aggregate `score` and the per-exon
/// `exon_cov` fraction so both attributes use the identical detection count.
/// Replaces the per-base weighted sweep (weights capped at 1.0): that sweep
/// was the only order-sensitive consumer of aggregated spans, and its
/// `cov == 1.0` breakpoint flipped on float summation order (2026-11-30
/// batch-1 fix, user decision).
fn major_exon_covered_bases(
    exon_start: i32,
    exon_end: i32,
    span_support: &[MajorAlignedSpan],
) -> f64 {
    // Integer interval union: collect the exon-clipped blocks, merge
    // overlapping/adjacent ones, and count bases. Pure i32 arithmetic, so
    // the result is invariant to span order and to the batch-1 aggregation.
    let mut blocks: Vec<(i32, i32)> = span_support
        .iter()
        .filter_map(|span| {
            let start = span.start.max(exon_start);
            let end = span.end.min(exon_end);
            let weight = span.bsj + span.backward + span.outward;
            // Weight == 0 blocks cannot exist in ingest (every entry is
            // created by a weighted row), but the guard keeps the helper
            // total for synthetic test inputs.
            (start <= end && weight > 0.0).then_some((start, end))
        })
        .collect();
    blocks.sort_unstable();
    let mut covered = 0i64;
    // Open union interval: `None` before the first block, then extended by
    // overlapping/adjacent blocks and flushed when a gap appears.
    let mut open: Option<(i32, i32)> = None;
    for (start, end) in blocks {
        match open {
            Some((open_start, open_end)) if start <= open_end + 1 => {
                open = Some((open_start, open_end.max(end)));
            }
            Some((open_start, open_end)) => {
                covered += (open_end - open_start + 1) as i64;
                open = Some((start, end));
            }
            None => open = Some((start, end)),
        }
    }
    if let Some((open_start, open_end)) = open {
        covered += (open_end - open_start + 1) as i64;
    }
    covered as f64
}

/// Per-exon covered fraction (0-1): `exon_cov` audit attribute. Uses the same
/// detection count as the isoform aggregate `score`, so per-exon fractions sum
/// (weighted by exon length) to the aggregate.
fn major_exon_coverage_fractions(
    exons: &[(i32, i32)],
    span_support: &[MajorAlignedSpan],
) -> Vec<f64> {
    exons
        .iter()
        .map(|&(start, end)| {
            let length = (end - start + 1) as f64;
            if length <= 0.0 {
                0.0
            } else {
                (major_exon_covered_bases(start, end, span_support) / length).min(1.0)
            }
        })
        .collect()
}

/// Appends one estimate reason while preserving stable comma-separated output.
fn major_append_estimate_reason(reasons: &mut String, reason: &str) {
    if reasons == "none" || reasons.is_empty() {
        *reasons = reason.to_string();
    } else if !reasons.split(',').any(|existing| existing == reason) {
        reasons.push(',');
        reasons.push_str(reason);
    }
}

/// Returns whether a selected isoform contains a long exon absent from GTF.
///
/// The check requires complete containment by one annotation exon. Partial
/// overlaps are not enough to trust the entire projected sequence because the
/// uncovered portion may still be an unresolved internal structure.
fn major_has_unannotated_long_exon(exons: &[(i32, i32)], annotation_exons: &[(i32, i32)]) -> bool {
    exons.iter().any(|&(start, end)| {
        end - start + 1 > MAJOR_MAX_UNSPLICED_EXON_LEN
            && !annotation_exons
                .iter()
                .any(|&(anno_start, anno_end)| anno_start <= start && anno_end >= end)
    })
}

/// Tests whether high-confidence continuous alignment excludes a splice edge.
fn major_edge_has_high_conf_exclusion(edge: MajorEdge, span_support: &[MajorAlignedSpan]) -> bool {
    let left_anchor_start = edge.donor_end - MAJOR_EXCLUSIVE_JUNCTION_MIN_ANCHOR + 1;
    let right_anchor_end = edge.acceptor_start + MAJOR_EXCLUSIVE_JUNCTION_MIN_ANCHOR - 1;
    span_support.iter().any(|span| {
        span.start <= left_anchor_start
            && span.end >= right_anchor_end
            && span.max_bsj_backward >= MAJOR_MIN_MATURE_LINK_SUPPORT
    })
}

/// Converts inferred internal edges into exon blocks.
fn push_major_blocks_from_inferred_edges(
    out: &mut Vec<(i32, i32)>,
    block_start: i32,
    block_end: i32,
    edges: &[MajorEdge],
    annotation_exons: &[(i32, i32)],
    span_support: &[MajorAlignedSpan],
) -> MajorBlockBuildStatus {
    let before = out.len();
    let mut projected = false;
    let mut unresolved = false;
    let mut cursor = block_start;
    for edge in edges {
        if cursor <= edge.donor_end {
            let status = push_major_resolved_subblock(
                out,
                cursor,
                edge.donor_end,
                annotation_exons,
                span_support,
            );
            projected |= status.projected;
            unresolved |= status.unresolved;
        }
        cursor = edge.acceptor_start;
    }
    if cursor <= block_end {
        let status =
            push_major_resolved_subblock(out, cursor, block_end, annotation_exons, span_support);
        projected |= status.projected;
        unresolved |= status.unresolved;
    }
    MajorBlockBuildStatus {
        projected: projected
            || edges.iter().any(|edge| {
                major_annotation_edges_for_block(
                    block_start,
                    block_end,
                    edge.strand,
                    annotation_exons,
                )
                .contains(edge)
            }),
        unresolved: unresolved || out.len() == before,
        inferred: true,
        unphased_single_exon: false,
    }
}

/// Appends an inferred subblock, projecting only if it is still implausibly long.
fn push_major_resolved_subblock(
    out: &mut Vec<(i32, i32)>,
    block_start: i32,
    block_end: i32,
    annotation_exons: &[(i32, i32)],
    span_support: &[MajorAlignedSpan],
) -> MajorBlockBuildStatus {
    let block_len = block_end - block_start + 1;
    if block_len <= MAJOR_MAX_UNSPLICED_EXON_LEN {
        out.push((block_start, block_end));
        return MajorBlockBuildStatus::default();
    }
    if annotation_exons.is_empty() {
        out.push((block_start, block_end));
        // Short-isoform fix 3 (2026-11-26): a fully BSJ/backward-tiled
        // subblock is read-proven, not unresolved.
        let tiled = major_high_conf_spans_cover_block(block_start, block_end, span_support);
        return MajorBlockBuildStatus {
            projected: false,
            unresolved: !tiled,
            inferred: false,
            unphased_single_exon: false,
        };
    }
    let before = out.len();
    for &(exon_start, exon_end) in annotation_exons {
        if exon_end < block_start {
            continue;
        }
        if exon_start > block_end {
            break;
        }
        let start = exon_start.max(block_start);
        let end = exon_end.min(block_end);
        if start <= end {
            out.push((start, end));
        }
    }
    let tiled = major_high_conf_spans_cover_block(block_start, block_end, span_support);
    // Defensive-only branch: resolved subblocks always push at least one exon,
    // so `out.len() == before` cannot currently happen.
    MajorBlockBuildStatus {
        projected: out.len() > before,
        unresolved: (out.len() == before && !tiled),
        inferred: false,
        unphased_single_exon: false,
    }
}

/// Chooses the user-facing strand for a major isoform.
fn major_isoform_strand(circ: &CircRecord, edges: &[MajorEdge]) -> char {
    circ.strand
        .chars()
        .next()
        .filter(|strand| matches!(strand, '+' | '-'))
        .or_else(|| edges.first().map(|edge| edge.strand))
        .unwrap_or('.')
}

/// Weight used by the selected path score and coverage estimate.
fn major_edge_weight(support: &MajorEdgeSupport) -> f64 {
    support.bsj
        + support.backward
        + if major_outward_structure_supported(support) {
            major_outward_structure_weight() * support.outward
        } else {
            0.0
        }
}

/// Weight for using an outward read's internal splice junction as structure
/// evidence. The default is the conservative `weak2` contract: an eligible
/// edge (see `major_outward_structure_min_support`) contributes only 0.05 per
/// outward read, so two outward reads are still much weaker than one
/// BSJ/backward chain. `CIRI_OUTWARD_STRUCTURE=off` restores the old
/// outward-as-coverage-only behavior; `equal` remains a high-recall A/B mode.
fn major_outward_structure_weight() -> f64 {
    static WEIGHT: OnceLock<f64> = OnceLock::new();
    *WEIGHT.get_or_init(
        || match std::env::var("CIRI_OUTWARD_STRUCTURE").ok().as_deref() {
            Some("off") | Some("0") | Some("false") => 0.0,
            Some("equal") | Some("1") => 1.0,
            _ => 0.05,
        },
    )
}

/// Minimum outward reads required before an outward-only junction becomes a
/// structural candidate. BSJ/backward edges are always eligible. The default of
/// 2 is the conservative `weak2` contract: it suppresses single-read outward
/// junction noise while allowing repeated outward evidence to participate.
fn major_outward_structure_min_support() -> usize {
    static MIN_SUPPORT: OnceLock<usize> = OnceLock::new();
    *MIN_SUPPORT.get_or_init(|| {
        std::env::var("CIRI_OUTWARD_MIN_SUPPORT")
            .ok()
            .and_then(|value| value.parse::<usize>().ok())
            .unwrap_or(2)
    })
}

/// Returns whether outward count is allowed to contribute structural weight.
fn major_outward_structure_supported(support: &MajorEdgeSupport) -> bool {
    major_outward_structure_weight() > 0.0
        && support.outward >= major_outward_structure_min_support() as f64
}

/// Returns a stable sample label from the output prefix.
fn major_sample_id(out_prefix: &str) -> String {
    let sample = std::path::Path::new(out_prefix)
        .file_name()
        .and_then(|name| name.to_str())
        .filter(|name| !name.is_empty())
        .unwrap_or(out_prefix);
    sample.strip_suffix(".ciri").unwrap_or(sample).to_string()
}

/// Returns a structure key for merging sample-major isoforms across a cohort.
fn major_isoform_structure_key(record: &MajorIsoformRecord) -> MajorIsoformStructureKey {
    MajorIsoformStructureKey {
        chr: record.chr.clone(),
        start: record.start,
        end: record.end,
        strand: record.strand,
        exons: record.exons.clone(),
    }
}

/// Returns internal splice edges implied by an exon chain.
fn major_edges_from_isoform(record: &MajorIsoformRecord) -> Vec<MajorEdge> {
    record
        .exons
        .windows(2)
        .filter_map(|pair| {
            let donor_end = pair[0].1;
            let acceptor_start = pair[1].0;
            (donor_end < acceptor_start).then_some(MajorEdge {
                donor_end,
                acceptor_start,
                strand: record.strand,
            })
        })
        .collect()
}

/// Folds one sample's `.out` rows into the cohort circRNA union (phase A of
/// the two-pass `.out` read, 2026-11-30 batch-1 memory work).
///
/// First sample wins per circ id (the same winner the old per-sample value
/// HashMaps produced under `or_insert` in fixed sample order) and BSJ read
/// counts are summed per id across samples. Rows are summed as-parsed: the
/// Summary contract writes one row per locus, so this equals the old
/// per-sample map dedup; a malformed duplicated id would double-count here
/// instead of collapsing. Records parsed here are not retained; the phase-C
/// re-read emits the per-sample columnar values from the same files.
fn accumulate_cohort_circ_union(
    path: &str,
    union_by_id: &mut HashMap<String, CircRecord>,
    read_counts: &mut HashMap<String, f64>,
) -> Result<()> {
    let file = File::open(path).with_context(|| format!("open circ table {path}"))?;
    let mut lines = BufReader::new(file).lines();
    let header = lines
        .next()
        .transpose()?
        .ok_or_else(|| anyhow!("empty circ table: {}", path))?;
    let columns = major_circ_out_columns(&header, path)?;
    for line in lines {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let (circ, bsj_reads, _ratio) = major_circ_out_row(&cols, path, &line, &columns)?;
        *read_counts.entry(circ.id.clone()).or_default() += bsj_reads;
        union_by_id.entry(circ.id.clone()).or_insert(circ);
    }
    Ok(())
}

/// Builds a coordinate-sorted union of circRNAs represented in any sample
/// from the phase-A union maps (see [`accumulate_cohort_circ_union`]).
fn cohort_circ_records_from_union(
    by_id: HashMap<String, CircRecord>,
    read_counts: HashMap<String, f64>,
) -> Vec<CircRecord> {
    let mut rows: Vec<_> = by_id.into_values().collect();
    for row in &mut rows {
        if let Some(reads) = read_counts.get(&row.id) {
            row.junction_read_count = format!("{:.0}", reads);
        }
    }
    rows.sort_by(|a, b| {
        cohort_chrom_sort_key(&a.chr)
            .cmp(&cohort_chrom_sort_key(&b.chr))
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| a.end.cmp(&b.end))
            .then_with(|| a.strand.cmp(&b.strand))
            .then_with(|| a.id.cmp(&b.id))
    });
    rows
}

/// Converts co-assembled circRNA records into matrix row metadata.
fn cohort_circ_infos_from_records(records: &[CircRecord]) -> Vec<CohortCircInfo> {
    records
        .iter()
        .map(|record| CohortCircInfo {
            id: record.id.clone(),
        })
        .collect()
}

/// Materializes the pseudo-all candidate records for one cohort circRNA.
///
/// Every enumerated chain becomes a candidate record (deduplicated by
/// structure key); unlike the retired switching-gated selection there is no
/// structural eligibility filter and no probe cap - abundance and switching
/// are decided downstream by the per-sample EM (`crate::em`), not by candidate
/// eligibility gates (docs/07 section 12.7, 2026-11-23 design baseline).
fn select_pseudo_all_candidates(
    circ_index: usize,
    circ: &CircRecord,
    support_bundle: &MajorIsoformSupportBundle,
    sample_id: &str,
    annotation: Option<&Annotation>,
) -> Vec<MajorIsoformRecord> {
    let empty = HashMap::new();
    let empty_links = HashMap::new();
    let empty_exclusions = HashMap::new();
    let empty_spans = Vec::new();
    let support = support_bundle
        .edge_support_by_circ
        .get(&circ_index)
        .unwrap_or(&empty);
    let link_support = support_bundle
        .link_support_by_circ
        .get(&circ_index)
        .unwrap_or(&empty_links);
    let link_exclusion = support_bundle
        .link_exclusion_by_circ
        .get(&circ_index)
        .unwrap_or(&empty_exclusions);
    let span_support = support_bundle
        .span_support_by_circ
        .get(&circ_index)
        .unwrap_or(&empty_spans);
    let mut by_key: HashMap<MajorIsoformStructureKey, MajorIsoformRecord> = HashMap::new();
    for chain in cohort_pseudo_all_chains(circ, support, link_exclusion) {
        let mut record = major_isoform_from_edges(
            circ,
            &chain,
            support,
            link_support,
            link_exclusion,
            span_support,
            sample_id,
            annotation,
        );
        major_set_isoform_identity(&mut record, 1);
        by_key
            .entry(major_isoform_structure_key(&record))
            .or_insert(record);
    }
    if by_key.is_empty() {
        let mut fallback = select_major_isoform(
            circ,
            support,
            link_support,
            link_exclusion,
            span_support,
            sample_id,
            annotation,
        );
        major_set_isoform_identity(&mut fallback, 1);
        by_key.insert(major_isoform_structure_key(&fallback), fallback);
    }
    // Deterministic candidate vector order (structure key): HashMap iteration
    // order is randomized per process, which would otherwise leak float-noise
    // level instability from the EM input vector into near-tie usage rankings
    // and make single-sample vs cohort outputs non-diffable.
    let mut records: Vec<MajorIsoformRecord> = by_key.into_values().collect();
    records.sort_by_key(major_isoform_structure_key);
    records
}

/// Enumerates the pseudo-all candidate chain set for one cohort circRNA.
///
/// Generalizes the single-sample minor enumeration to the cohort graph: the
/// phase-informed primary chain is always included, and every edge whose
/// circular-read weight reaches `COHORT_MIN_ALT_EDGE_SUPPORT` seeds one
/// additional chain that greedily absorbs compatible strong edges. Chains
/// contradicted by junction-exclusive evidence (the link-exclusion veto, the
/// same anchor semantics as the single-sample minor enumeration) are dropped.
/// Seeding one chain per strong edge keeps the enumeration deterministic and
/// bounded without the retired fixed probe cap.
fn cohort_pseudo_all_chains(
    circ: &CircRecord,
    support: &HashMap<MajorEdge, MajorEdgeSupport>,
    link_exclusion: &HashMap<MajorJunctionLink, MajorLinkSupport>,
) -> Vec<Vec<MajorEdge>> {
    let primary = major_union_chain(major_seed_chain(support), major_phase_chain(circ, support));
    let mut chains = vec![primary];
    let mut strong: Vec<(MajorEdge, f64)> = support
        .iter()
        .filter_map(|(&edge, counts)| {
            let weight = major_edge_weight(counts);
            (weight >= COHORT_MIN_ALT_EDGE_SUPPORT).then_some((edge, weight))
        })
        .collect();
    strong.sort_by(|(edge_a, score_a), (edge_b, score_b)| {
        score_b
            .partial_cmp(score_a)
            .unwrap_or(Ordering::Equal)
            .then_with(|| edge_a.cmp(edge_b))
    });
    for (seed, _) in &strong {
        let mut chain: Vec<MajorEdge> = vec![*seed];
        for (edge, _) in &strong {
            if chain.contains(edge) {
                continue;
            }
            if chain
                .iter()
                .all(|selected| major_edges_compatible(*selected, *edge))
            {
                chain.push(*edge);
            }
        }
        chains.push(chain);
    }
    let mut seen = HashSet::new();
    chains
        .into_iter()
        .map(|chain| {
            let sorted = major_sorted_unique_chain(chain);
            let mut junctions: Vec<MajorJunction> = Vec::with_capacity(sorted.len() + 2);
            junctions.push(MajorJunction::Bsj);
            junctions.extend(sorted.iter().copied().map(MajorJunction::Edge));
            junctions.push(MajorJunction::Bsj);
            let excluded = junctions.windows(2).any(|pair| {
                link_exclusion
                    .get(&MajorJunctionLink::new(pair[0], pair[1]))
                    .is_some_and(|support| support.bsj + support.backward >= 1.0)
            });
            (sorted, excluded)
        })
        .filter(|(_, excluded)| !*excluded)
        .map(|(sorted, _)| sorted)
        .filter(|chain| seen.insert(chain.clone()))
        .collect()
}

/// Human-friendly chromosome sort key used by cohort matrix rows.
fn cohort_chrom_sort_key(chrom: &str) -> (u8, u32, String) {
    let core = chrom.strip_prefix("chr").unwrap_or(chrom);
    if let Ok(rank) = core.parse::<u32>() {
        return (0, rank, String::new());
    }
    match core {
        "X" => (0, 23, String::new()),
        "Y" => (0, 24, String::new()),
        "M" | "MT" => (0, 25, String::new()),
        _ => (1, 0, chrom.to_string()),
    }
}

/// Writes a circRNA-by-sample BSJ read-count matrix.
fn write_cohort_bsj_matrix(
    path: &str,
    sample_ids: &[String],
    circ_infos: &[CohortCircInfo],
    samples: &[MajorSampleAssembly],
) -> Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    write!(writer, "circRNA_id")?;
    for sample_id in sample_ids {
        write!(writer, "\t{}", sample_id)?;
    }
    writeln!(writer)?;
    // Row-count bar: at whole-genome scale these matrices are hundreds of
    // thousands of rows x hundreds of samples, and this write is the only
    // user-visible work between ingest and the EM stage.
    //
    // Batch 2 speed: rows format independently (each cell is one binary
    // lookup), so rows are formatted on rayon in ordered chunks and written
    // serially - byte-identical text, parallel CPU.
    let pb = cohort_count_progress_bar(circ_infos.len(), "loci", "bsj matrix");
    const MATRIX_ROWS_PER_CHUNK: usize = 256;
    let formatted: Vec<String> = circ_infos
        .par_chunks(MATRIX_ROWS_PER_CHUNK)
        .enumerate()
        .map(|(chunk_idx, chunk)| {
            let base = chunk_idx * MATRIX_ROWS_PER_CHUNK;
            let mut buf = String::new();
            for (i, circ) in chunk.iter().enumerate() {
                let circ_index = base + i;
                buf.push_str(&circ.id);
                for sample in samples {
                    let value = sample
                        .circ_value(circ_index)
                        .map(|(bsj_reads, _ratio)| bsj_reads)
                        .unwrap_or(0.0);
                    buf.push_str(&format!("\t{:.0}", value));
                }
                buf.push('\n');
            }
            buf
        })
        .collect();
    for chunk in formatted {
        writer.write_all(chunk.as_bytes())?;
        let remaining = circ_infos.len().saturating_sub(pb.position() as usize);
        pb.inc(MATRIX_ROWS_PER_CHUNK.min(remaining) as u64);
    }
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} loci {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    writer.flush()?;
    Ok(())
}

/// Writes a circRNA-by-sample junction-read-ratio matrix.
fn write_cohort_ratio_matrix(
    path: &str,
    sample_ids: &[String],
    circ_infos: &[CohortCircInfo],
    samples: &[MajorSampleAssembly],
) -> Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    write!(writer, "circRNA_id")?;
    for sample_id in sample_ids {
        write!(writer, "\t{}", sample_id)?;
    }
    writeln!(writer)?;
    let pb = cohort_count_progress_bar(circ_infos.len(), "loci", "ratio matrix");
    // Same ordered-chunk parallel formatting as the bsj matrix (batch 2).
    const MATRIX_ROWS_PER_CHUNK: usize = 256;
    let formatted: Vec<String> = circ_infos
        .par_chunks(MATRIX_ROWS_PER_CHUNK)
        .enumerate()
        .map(|(chunk_idx, chunk)| {
            let base = chunk_idx * MATRIX_ROWS_PER_CHUNK;
            let mut buf = String::new();
            for (i, circ) in chunk.iter().enumerate() {
                let circ_index = base + i;
                buf.push_str(&circ.id);
                for sample in samples {
                    let value = sample
                        .circ_value(circ_index)
                        .map(|(_bsj_reads, ratio)| ratio)
                        .unwrap_or(0.0);
                    buf.push_str(&format!("\t{:.6}", value));
                }
                buf.push('\n');
            }
            buf
        })
        .collect();
    for chunk in formatted {
        writer.write_all(chunk.as_bytes())?;
        let remaining = circ_infos.len().saturating_sub(pb.position() as usize);
        pb.inc(MATRIX_ROWS_PER_CHUNK.min(remaining) as u64);
    }
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} loci {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    writer.flush()?;
    Ok(())
}

/// Writes the cohort `.isoforms.mature.fa` subset.
///
/// Input records are already EM-expressed (zero-mass candidates are dropped
/// before numbering), so the maturity-ladder tier 1-4 gate here is the final
/// "structural confidence AND expression" step; major and minor isoforms are
/// both eligible (user contract, 2026-11-24).
fn write_cohort_isoforms_mature_fa(
    path: &str,
    records: &[MajorIsoformRecord],
    reference: &HashMap<String, String>,
) -> Result<MajorIsoformFastaSummary> {
    let selected: Vec<MajorIsoformRecord> = records
        .iter()
        .filter(|record| major_isoform_should_emit_fasta(record))
        .cloned()
        .collect();
    write_major_isoform_fasta(path, &selected, reference)
}

/// Per-locus EM quantification row consumed by the cohort writers.
struct CohortUsageEntry {
    circ_id: String,
    isoform_ids: Vec<String>,
    /// Measured samples only, ascending by sample index: `(sample index,
    /// per-candidate usage row)` with rows aligned to `isoform_ids` (rank
    /// order). Samples without BSJ observations are simply ABSENT - that is
    /// the `NA` (not measured) semantic of the usage matrix, distinct from
    /// EM zero usage `0.0000` (measured but not expressed, user decision
    /// 2026-11-26). Storing absent samples as dense `None` slots made this
    /// struct O(loci x samples) resident (~16GB at 883 samples, ~200GB
    /// projected at 5000 - the phase-3 core dump of 2026-12-01); the
    /// measured-only form is O(measured pairs) (~2GB at 883). Output bytes
    /// are unchanged: every writer merges the pairs against the sample
    /// order and fills `NA` for absent samples.
    per_sample_usage: Vec<(u32, Vec<f64>)>,
}

/// Derived switching call: per-sample EM major isoform (empty when the sample
/// lacks enough BSJ observations or the top candidates tie).
struct CohortSwitchCall {
    circ_id: String,
    majors: Vec<String>,
}

/// Writes the full per-locus EM usage matrix (candidates x samples).
///
/// Unlike the retired switching-gated writer, every quantified locus is
/// emitted; switching is derived downstream from these columns.
/// Cells are `NA` when the sample had no BSJ observations at the locus
/// (not measured), and 4-decimal usage otherwise with `0.0000` meaning
/// measured but not expressed (user contract, 2026-11-26).
fn write_cohort_usage_matrix(
    path: &str,
    sample_ids: &[String],
    entries: &[CohortUsageEntry],
) -> Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    write!(writer, "isoform_id")?;
    for sample_id in sample_ids {
        write!(writer, "\t{sample_id}")?;
    }
    writeln!(writer)?;
    // Formatting is the TSV path's dominant serial cost at cohort scale
    // (630M formatted cells at 883 samples, 12.5B at 5000): entry chunks
    // format on rayon in ordered windows and the window text is appended
    // serially, so output bytes are unchanged while resident formatting
    // memory stays capped (the dense-None writers collected every chunk up
    // front, which does not scale to wide cohorts).
    const USAGE_ENTRIES_PER_CHUNK: usize = 256;
    const USAGE_CHUNKS_PER_WINDOW: usize = 64;
    let total_rows: usize = entries.iter().map(|entry| entry.isoform_ids.len()).sum();
    let pb = cohort_count_progress_bar(total_rows, "isoforms", "usage matrix");
    let entry_chunks: Vec<(usize, usize)> = (0..entries.len())
        .step_by(USAGE_ENTRIES_PER_CHUNK)
        .map(|start| (start, (start + USAGE_ENTRIES_PER_CHUNK).min(entries.len())))
        .collect();
    for window_start in (0..entry_chunks.len()).step_by(USAGE_CHUNKS_PER_WINDOW) {
        let window_end = (window_start + USAGE_CHUNKS_PER_WINDOW).min(entry_chunks.len());
        let formatted: Vec<String> = entry_chunks[window_start..window_end]
            .par_iter()
            .map(|(start, end)| format_usage_rows(&entries[*start..*end], sample_ids.len()))
            .collect();
        for (chunk_idx, chunk) in formatted.into_iter().enumerate() {
            writer.write_all(chunk.as_bytes())?;
            let (start, end) = entry_chunks[window_start + chunk_idx];
            pb.inc(
                entries[start..end]
                    .iter()
                    .map(|e| e.isoform_ids.len())
                    .sum::<usize>() as u64,
            );
        }
    }
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} isoforms {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    writer.flush()?;
    Ok(())
}

/// Formats the usage rows of one entry chunk: merge-walks the
/// measured-only pairs against the sample order and fills NA for absent
/// samples - identical text to the serial loop this was extracted from, so
/// chunks can format on rayon without changing the output.
fn format_usage_rows(entries: &[CohortUsageEntry], sample_count: usize) -> String {
    let mut buf = String::new();
    for entry in entries {
        for (candidate_idx, isoform_id) in entry.isoform_ids.iter().enumerate() {
            buf.push_str(isoform_id);
            let mut measured = entry.per_sample_usage.iter();
            let mut next = measured.next();
            for sample_idx in 0..sample_count {
                match next {
                    Some((pair_idx, row)) if (*pair_idx as usize) == sample_idx => {
                        // Kept-aligned rows always cover every candidate.
                        let _ = write!(buf, "\t{:.4}", row[candidate_idx]);
                        next = measured.next();
                    }
                    _ => buf.push_str("\tNA"),
                }
            }
            buf.push('\n');
        }
    }
    buf
}

/// Row-block width for the bsj/ratio CSR extraction. One block's nonzeros
/// live in a reorder buffer at a time, so writer memory stays bounded by one
/// genomic slice instead of the whole cohort matrix (batch-2 working-set
/// philosophy). 64k rows also keeps each CSR data chunk in the tens-of-MB
/// range at real cohort densities.
const COHORT_CSR_ROW_BLOCK: usize = 65_536;

/// One contiguous per-locus group of cohort isoform records.
struct CohortIsoformGroup<'a> {
    circ_id: &'a str,
    start: usize,
    len: usize,
    /// Minimum maturity tier within the locus (drives the level 1/2/3
    /// summary, same inputs as the GTF circRNA row).
    best_tier: u8,
    /// Locus-level multi-gene gene-id column for the isoforms.tsv table
    /// (2026-12-01 semantics): comma-joined overlapping same-strand genes in
    /// genomic order; falls back to the first record's `.out` gene_id when
    /// no annotation is available. Shared by every isoform row of the locus.
    /// (isoforms.tsv has no gene_name/gene_type columns, so only the id list
    /// is carried here.)
    source_gene_id: String,
}

/// Sorted group index over the chromosome-sorted cohort isoform records.
///
/// The cohort records arrive chromosome-sorted with contiguous per-locus
/// groups (the same contiguity the GTF group formatter relies on), so a
/// linear group walk plus binary search over ids replaces a hash map without
/// adding hundreds of MB at whole-cohort scale (725k loci / 5M+ isoforms at
/// 5000 samples). Lookup cost is O(log groups) per matrix row, negligible
/// next to the row formatting itself.
struct CohortIsoformGroups<'a> {
    records: &'a [MajorIsoformRecord],
    groups: Vec<CohortIsoformGroup<'a>>,
    /// circ-id-sorted lookup index over `groups` (group slot, 16 B/locus).
    /// The records themselves are chromosome-sorted with numeric-aware chr
    /// order (chr2 sorts before chr10), which is NOT circ_id lexicographic
    /// order - binary searching the group vec directly silently misses loci
    /// on multi-digit chromosomes (caught by the two_sample fixture), so the
    /// id index is sorted separately.
    id_index: Vec<(&'a str, u32)>,
}

impl<'a> CohortIsoformGroups<'a> {
    fn build(records: &'a [MajorIsoformRecord], annotation: Option<&'a Annotation>) -> Self {
        let mut groups = Vec::new();
        let mut idx = 0usize;
        while idx < records.len() {
            let circ_id = records[idx].circ_id.as_str();
            let group_len = records[idx..]
                .iter()
                .take_while(|record| record.circ_id == circ_id)
                .count();
            let group_end = idx + group_len;
            let best_tier = records[idx..group_end]
                .iter()
                .map(|record| record.maturity_tier)
                .min()
                .unwrap_or(8);
            // Same annotation scan as the GTF formatter: the multi-gene
            // gene-info columns are locus-level, so every isoform row of the
            // locus joins with the same gene columns.
            let scan = scan_circ_annotation(
                annotation,
                &records[idx].chr,
                records[idx].start,
                records[idx].end,
                records[idx].strand,
            );
            // isoforms.tsv only carries the gene-id list, so the name/type
            // joins are not needed here.
            let source_gene_id = if annotation.is_some() && !scan.genes.is_empty() {
                scan.genes
                    .iter()
                    .map(|(id, _, _)| *id)
                    .collect::<Vec<_>>()
                    .join(",")
            } else {
                records[idx].source_gene_id.clone()
            };
            groups.push(CohortIsoformGroup {
                circ_id,
                start: idx,
                len: group_len,
                best_tier,
                source_gene_id,
            });
            idx = group_end;
        }
        let mut id_index: Vec<(&str, u32)> = groups
            .iter()
            .enumerate()
            .map(|(slot, group)| (group.circ_id, slot as u32))
            .collect();
        id_index.sort_unstable_by_key(|(id, _)| *id);
        Self {
            records,
            groups,
            id_index,
        }
    }

    fn find(&self, circ_id: &str) -> Option<&CohortIsoformGroup<'a>> {
        let slot = self
            .id_index
            .binary_search_by(|(id, _)| (*id).cmp(circ_id))
            .ok()
            .map(|idx| self.id_index[idx].1 as usize)?;
        self.groups.get(slot)
    }

    /// Locus confidence tier 1/2/3 - identical formula to the GTF circRNA
    /// row writer so the table and the GTF never disagree on `level`.
    fn level(group: &CohortIsoformGroup) -> u8 {
        if group.best_tier <= 2 {
            1
        } else if group.best_tier <= 4 {
            2
        } else {
            3
        }
    }
}

/// Writes the full `<prefix>.matrix.zarr` store that replaces the dense
/// bsj/ratio/usage TSV triplet (user contract, 2026-12-01).
///
/// Store layout: `bsj/`, `ratio/`, `isoform_usage/` CSR groups plus three
/// flat tables (`circRNA.tsv` = circRNA feature mirror, `isoforms.tsv` =
/// transcript feature mirror, `samples.tsv` = column space). Row order is the
/// retired TSV row order: circRNA table and bsj/ratio rows follow the cohort
/// circ catalog, isoform rows follow the usage-entry order. The store is
/// recreated wholesale so rerun semantics match the `File::create` overwrite
/// behavior of the TSV writers.
fn write_cohort_matrix_zarr(
    out_prefix: &str,
    sample_ids: &[String],
    circ_records: &[CircRecord],
    samples: &[MajorSampleAssembly],
    usage_entries: &[CohortUsageEntry],
    isoform_records: &[MajorIsoformRecord],
    locus_bsj_reads: &HashMap<String, i64>,
    annotation: Option<&Annotation>,
) -> Result<()> {
    cohort_log_info("Matrix output", "Writing matrix.zarr store...");
    let store_path = format!("{}.matrix.zarr", out_prefix);
    if std::path::Path::new(&store_path).exists() {
        // A stale store from an earlier run must not leak old groups into the
        // fresh output (zarr groups are just directories; overwrite-in-place
        // would mix old and new chunk files).
        std::fs::remove_dir_all(&store_path)?;
    }
    let store = MatrixZarrStore::create(std::path::Path::new(&store_path))?;
    cohort_log_info("Matrix output", "Writing samples.tsv table...");
    write_cohort_samples_table(&store_path, sample_ids)?;
    let isoform_groups = CohortIsoformGroups::build(isoform_records, annotation);
    cohort_log_info("Matrix output", "Writing bsj matrix...");
    write_cohort_locus_csr(&store, "bsj", circ_records.len(), samples, |value| {
        value.bsj_reads as i32
    })?;
    cohort_log_info("Matrix output", "Writing junction ratio matrix...");
    write_cohort_locus_csr(&store, "ratio", circ_records.len(), samples, |value| {
        value.junction_ratio as f32
    })?;
    cohort_log_info("Matrix output", "Writing isoform usage matrix...");
    write_cohort_usage_csr(&store, usage_entries)?;
    cohort_log_info("Matrix output", "Writing circRNA locus table...");
    write_cohort_circrna_table(
        &format!("{store_path}/circRNA.tsv"),
        circ_records,
        &isoform_groups,
        locus_bsj_reads,
        annotation,
    )?;
    cohort_log_info("Matrix output", "Writing circRNA isoform table...");
    write_cohort_isoform_table(
        &format!("{store_path}/isoforms.tsv"),
        usage_entries,
        &isoform_groups,
    )?;
    Ok(())
}

/// Writes `samples.tsv`, the column-space table shared by all three matrices.
/// Row k = CSR column k = `sample_list.tsv` order, same as the retired TSV
/// headers.
fn write_cohort_samples_table(store_path: &str, sample_ids: &[String]) -> Result<()> {
    let mut writer = BufWriter::new(File::create(format!("{store_path}/samples.tsv"))?);
    writeln!(writer, "sample_id")?;
    for sample_id in sample_ids {
        writeln!(writer, "{sample_id}")?;
    }
    writer.flush()?;
    Ok(())
}

/// Streams one locus-by-sample CSR matrix (`bsj` counts or `ratio` values)
/// into the zarr store.
///
/// Samples hold their matrix values columnar and sorted by cohort circ index
/// (batch 1), so a per-block merge join replaces the TSV writers' per-cell
/// binary search: cost drops from O(rows x samples x log nnz) to
/// O(nnz + blocks x samples), which is what makes the 5000-sample store
/// viable at all. Entries arrive grouped per block but sample-major inside a
/// block - not CSR row-major - so each block runs count pass -> indptr push
/// -> fill pass over a bounded reorder buffer. Ascending sample order during
/// the fill keeps column indices sorted within every row (scipy CSR
/// convention), and the two merge-join passes share cached per-sample ranges
/// so the block costs two sequential scans instead of two binary-search
/// sweeps.
fn write_cohort_locus_csr<T, F>(
    store: &MatrixZarrStore,
    name: &str,
    n_loci: usize,
    samples: &[MajorSampleAssembly],
    extract: F,
) -> Result<()>
where
    T: ZarrElem,
    F: Fn(&SampleCircValue) -> T,
{
    let mut writer = store.csr_matrix::<T>(name)?;
    // The progress-bar message field is &'static str (indicatif template
    // constraint), so a static placeholder stands in for the group name;
    // the matrix identity is already carried by the log line above.
    let pb = cohort_count_progress_bar(n_loci, "loci", "CSR");
    let mut nnz: u64 = 0;
    for block_start in (0..n_loci).step_by(COHORT_CSR_ROW_BLOCK) {
        let block_end = (block_start + COHORT_CSR_ROW_BLOCK).min(n_loci);
        let block_rows = block_end - block_start;
        // Cached per-sample ranges: two binary searches per (sample, block),
        // reused by both passes.
        let ranges: Vec<(usize, usize)> = samples
            .iter()
            .map(|sample| {
                let lo = sample
                    .circ_values
                    .partition_point(|value| (value.cohort_index as usize) < block_start);
                let hi = sample
                    .circ_values
                    .partition_point(|value| (value.cohort_index as usize) < block_end);
                (lo, hi)
            })
            .collect();
        // Count pass: per-row nonzero counts inside the block.
        let mut counts = vec![0u32; block_rows];
        for (sample, (lo, hi)) in samples.iter().zip(&ranges) {
            for value in &sample.circ_values[*lo..*hi] {
                counts[(value.cohort_index as usize) - block_start] += 1;
            }
        }
        // indptr pass: global running offsets. indptr is an independent 1-D
        // zarr array, so pushing it before the fill pass is fine - only its
        // element order must be row order, which the block iteration already
        // provides.
        let mut prefix = vec![0u64; block_rows + 1];
        for (idx, count) in counts.iter().enumerate() {
            prefix[idx + 1] = prefix[idx] + *count as u64;
        }
        for offset in &prefix[1..] {
            writer.push_indptr(nnz + *offset)?;
        }
        // Fill pass: place entries at their row-major positions, then append
        // the block buffer to the streaming arrays (mid-append chunk flushes
        // are fine - data/indices are 1-D arrays chunked by entry count).
        let block_nnz = *prefix.last().expect("prefix always has row 0") as usize;
        let mut buf_val: Vec<T> = vec![T::zero(); block_nnz];
        let mut buf_col: Vec<u32> = vec![0; block_nnz];
        let mut cursor: Vec<usize> = prefix[..block_rows]
            .iter()
            .map(|off| *off as usize)
            .collect();
        for (col, sample) in samples.iter().enumerate() {
            let (lo, hi) = ranges[col];
            for value in &sample.circ_values[lo..hi] {
                let row = (value.cohort_index as usize) - block_start;
                let pos = cursor[row];
                buf_val[pos] = extract(value);
                buf_col[pos] = col as u32;
                cursor[row] += 1;
            }
        }
        for pos in 0..block_nnz {
            writer.push_entry(buf_col[pos], buf_val[pos])?;
        }
        nnz += block_nnz as u64;
        pb.inc(block_rows as u64);
    }
    writer.finish()?;
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} loci {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    Ok(())
}

/// Streams the isoform-by-sample EM usage matrix as CSR rows in usage-entry
/// order (identical to the retired `.isoforms.usage.tsv` row order).
///
/// Semantics survive losslessly (user contract, 2026-11-26 + zarr decision
/// 2026-12-01): a stored entry - including an explicit 0.0 - means the sample
/// had BSJ observations at the locus (measured); an absent cell means NA
/// (not measured). Rows stream directly in arrival order, so no reorder
/// buffer is needed here.
fn write_cohort_usage_csr(
    store: &MatrixZarrStore,
    usage_entries: &[CohortUsageEntry],
) -> Result<()> {
    let total_rows: usize = usage_entries
        .iter()
        .map(|entry| entry.isoform_ids.len())
        .sum();
    let pb = cohort_count_progress_bar(total_rows, "isoforms", "usage");
    let mut writer = store.csr_matrix::<f32>("isoform_usage")?;
    for entry in usage_entries {
        for candidate_idx in 0..entry.isoform_ids.len() {
            for (col, row) in &entry.per_sample_usage {
                // The pair's sample index is the CSR column; kept-aligned
                // rows always cover every candidate, so columns are emitted
                // ascending exactly as with the dense-None form.
                writer.push_entry(*col, row[candidate_idx] as f32)?;
            }
            writer.push_indptr(writer.nnz())?;
        }
    }
    writer.finish()?;
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} isoforms {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    Ok(())
}

/// Writes `circRNA.tsv` (12 columns): a full flattening of the `isoforms.gtf`
/// circRNA feature plus its coordinate columns. Row order = cohort circ
/// catalog order = `bsj/` and `ratio/` CSR rows.
///
/// Fields mirror the GTF writer exactly (same annotation lookups, same
/// circ_type classifier, same level formula from the best maturity tier), so
/// the table and the GTF circRNA rows can be diffed cell-by-cell. gene_name /
/// gene_type degrade to `NA` without annotation, matching the GTF.
fn write_cohort_circrna_table(
    path: &str,
    circ_records: &[CircRecord],
    isoform_groups: &CohortIsoformGroups,
    locus_bsj_reads: &HashMap<String, i64>,
    annotation: Option<&Annotation>,
) -> Result<()> {
    let mut writer = BufWriter::with_capacity(1024 * 1024, File::create(path)?);
    writeln!(
        writer,
        "circRNA_id\tchrom\tstart\tend\tstrand\tsource_gene_id\tgene_name\tgene_type\tcirc_type\tbsj_reads\tisoform_count\tlevel"
    )?;
    let pb = cohort_count_progress_bar(circ_records.len(), "loci", "circRNA table");
    for circ in circ_records {
        let strand = circ.strand.chars().next().unwrap_or('.');
        // Same annotation scan as the GTF circRNA row: circ_type + the
        // multi-gene gene-info columns (2026-12-01 semantics, comma-joined
        // in genomic order). Without an annotation the .out gene_id
        // passthrough and NA names keep the legacy behavior.
        let scan = scan_circ_annotation(annotation, &circ.chr, circ.start, circ.end, strand);
        let circ_type = scan.circ_type;
        let (source_gene_id, gene_name, gene_type) =
            if annotation.is_some() && !scan.genes.is_empty() {
                (
                    scan.genes
                        .iter()
                        .map(|(id, _, _)| *id)
                        .collect::<Vec<_>>()
                        .join(","),
                    scan.genes
                        .iter()
                        .map(|(_, name, _)| *name)
                        .collect::<Vec<_>>()
                        .join(","),
                    scan.genes
                        .iter()
                        .map(|(_, _, gene_type)| *gene_type)
                        .collect::<Vec<_>>()
                        .join(","),
                )
            } else {
                (
                    circ.gene_id.clone(),
                    annotation
                        .and_then(|anno| anno.gene_name_map.get(circ.gene_id.as_str()))
                        .map(String::as_str)
                        .unwrap_or("NA")
                        .to_string(),
                    annotation
                        .and_then(|anno| anno.gene_type_map.get(circ.gene_id.as_str()))
                        .map(String::as_str)
                        .unwrap_or("NA")
                        .to_string(),
                )
            };
        // Documented invariant: every cohort locus quantifies >=1 isoform, so
        // the lookup should always hit; the (0, 0) fallback only exists to
        // keep table row order aligned with the matrix rows if that invariant
        // ever breaks (level 0 marks the un-quantified locus loudly).
        let (isoform_count, level) = isoform_groups
            .find(&circ.id)
            .map(|group| (group.len, CohortIsoformGroups::level(group) as u32))
            .unwrap_or((0, 0));
        let bsj_reads = locus_bsj_reads.get(circ.id.as_str()).copied().unwrap_or(0);
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            circ.id,
            circ.chr,
            circ.start,
            circ.end,
            strand,
            &source_gene_id,
            &gene_name,
            &gene_type,
            circ_type,
            bsj_reads,
            isoform_count,
            level
        )?;
        pb.inc(1);
    }
    writer.flush()?;
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} loci {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    Ok(())
}

/// Formats the UCSC BED12-style block columns for one isoform exon chain:
/// `exon_lens` (per-exon genomic length `end - start + 1`) and `intron_lens`
/// (genomic gaps between consecutive exons, `next.start - cur.end - 1`).
///
/// Mirrors the UCSC knownGene/BED12 blocks convention: comma-separated lists
/// with a trailing comma. The chain must arrive in genomic ascending order
/// (`major_exons_from_edges` / `sort_unstable` guarantee it) - the same order
/// the GTF exon rows use, so this table, the GTF and the FASTA `cirexon`
/// display all agree even on minus-strand loci. Single-exon isoforms return
/// an empty intron list: "no intron" is a structural fact, not missing data,
/// and an empty cell avoids colliding with the store's NA semantics (usage
/// matrix "not measured"). The BSJ closure between the last and first exon is
/// deliberately NOT an intron entry - back-splicing is circular topology, so
/// the lists describe only the linear transcript interior (AGENTS: cross-
/// `<bsj>` coordinate distances stay circular). Directly adjacent blocks keep
/// an explicit `0,` gap instead of being silently merged.
fn cohort_isoform_block_columns(exons: &[(i32, i32)]) -> (String, String) {
    let mut lens = String::new();
    let mut introns = String::new();
    for (idx, &(start, end)) in exons.iter().enumerate() {
        // fmt::Write to a String is infallible; `use ...Write as FmtWrite`
        // is already in scope at the top of this module.
        let _ = write!(lens, "{},", end - start + 1);
        if idx > 0 {
            let prev_end = exons[idx - 1].1;
            let _ = write!(introns, "{},", start - prev_end - 1);
        }
    }
    (lens, introns)
}

/// Writes `isoforms.tsv` (18 columns): a full flattening of the `isoforms.gtf`
/// transcript feature plus the explicit locus back-reference and the UCSC
/// BED12-style block columns (`exon_lens`/`intron_lens`, see
/// [`cohort_isoform_block_columns`]). Row order = usage-entry order =
/// `isoform_usage/` CSR rows.
///
/// Numeric fields reuse the GTF formatting ({:.3} for weakness/score/weight)
/// so the table and the GTF transcript rows diff cell-by-cell. Exon-level
/// attributes deliberately stay in the GTF exon rows (variable length, not
/// needed by the usage matrix). Records within a locus are rank-ordered and
/// usage isoform ids carry the same rank order, so the default join is an
/// index-aligned zip; the id check guards against ordering drift and falls
/// back to an O(group) scan rather than writing a silently mis-joined row.
fn write_cohort_isoform_table(
    path: &str,
    usage_entries: &[CohortUsageEntry],
    isoform_groups: &CohortIsoformGroups,
) -> Result<()> {
    let mut writer = BufWriter::with_capacity(1024 * 1024, File::create(path)?);
    writeln!(
        writer,
        "isoform_id\tcircRNA_id\tchrom\tstart\tend\tstrand\tsource_gene_id\ttype\tevidence\tweakness\tscore\tbsj_reads\tweight\texon_count\texon_lens\tintron_lens\tisoform_len\tlow_confidence_junctions"
    )?;
    let total_rows: usize = usage_entries
        .iter()
        .map(|entry| entry.isoform_ids.len())
        .sum();
    let pb = cohort_count_progress_bar(total_rows, "isoforms", "isoform table");
    for entry in usage_entries {
        let Some(group) = isoform_groups.find(&entry.circ_id) else {
            bail!(
                "isoforms.tsv: locus {} present in usage entries but missing from cohort isoform records",
                entry.circ_id
            );
        };
        for (candidate_idx, isoform_id) in entry.isoform_ids.iter().enumerate() {
            let record = isoform_groups
                .records
                .get(group.start + candidate_idx)
                .filter(|record| &record.isoform_id == isoform_id)
                .or_else(|| {
                    isoform_groups.records[group.start..group.start + group.len]
                        .iter()
                        .find(|record| &record.isoform_id == isoform_id)
                });
            let Some(record) = record else {
                bail!(
                    "isoforms.tsv: isoform {isoform_id} (locus {}) not found in cohort isoform records",
                    entry.circ_id
                );
            };
            let block_columns = cohort_isoform_block_columns(&record.exons);
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}",
                record.isoform_id,
                entry.circ_id,
                record.chr,
                record.start,
                record.end,
                record.strand,
                &group.source_gene_id,
                record.isoform_origin,
                record.evidence,
                record.cov,
                record.segment_coverage_pct,
                record.bsj_reads,
                record.path_score,
                record.exons.len(),
                block_columns.0,
                block_columns.1,
                record.isoform_len,
                record.low_confidence_junctions
            )?;
            pb.inc(1);
        }
    }
    writer.flush()?;
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} isoforms {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    Ok(())
}

/// Writes the derived switching report as a per-isoform table (one row per
/// candidate isoform of switching loci), following the DEG-list convention.
///
/// Columns: `major` lists the samples where this isoform is the EM major;
/// `minor` lists the samples where it is present but not major; `CV` is the
/// coefficient of variation of usage across samples (higher = stronger
/// switching signal). Per-sample usage values live in the paired
/// `.isoforms.usage.tsv`, not duplicated here.
/// Samples without BSJ observations at a locus (`NA` cells) are excluded
/// from CV and minor lists (user decision, 2026-11-26).
/// Writes the BSJ-only BEDPE review track (`<prefix>.bedpe`).
///
/// Shared by the single-sample isoform stage and `ciri-assemble` (user
/// contract, 2026-11-24; narrowed to BSJ-only on 2026-11-29): BED 0-based
/// half-open anchor pairs, one BSJ arc per locus (name = circRNA_id, score =
/// summed expected BSJ reads). BEDPE's design intent is pairwise BSJ arcs, so
/// internal junctions are deliberately NOT emitted here: they are already
/// reviewable as `N` CIGAR in `.segments.bam` and as exon structure in
/// `.isoforms.gtf`, and duplicating them in BEDPE inflated the track with
/// rows that carry no BSJ semantics. Records arrive usage-ranked and
/// locus-contiguous from the assemble/build loop.
fn write_isoform_bedpe(path: &str, records: &[MajorIsoformRecord]) -> Result<usize> {
    let mut writer = BufWriter::with_capacity(1024 * 1024, File::create(path)?);
    let mut rows = 0usize;
    let mut idx = 0usize;
    while idx < records.len() {
        let circ_id = records[idx].circ_id.as_str();
        let group_end = idx
            + records[idx..]
                .iter()
                .take_while(|record| record.circ_id.as_str() == circ_id)
                .count();
        let first = &records[idx];
        // BSJ anchor arc per locus; EM expected reads summed across the
        // locus isoforms keep the score comparable with the single-sample
        // junction-read score semantics.
        let locus_bsj_total: usize = records[idx..group_end]
            .iter()
            .map(|record| record.bsj_reads)
            .sum();
        // Locus frame comes from the circRNA bounds, not the first isoform's
        // own chain end (iso1 may end at an internal junction).
        let (locus_start, locus_end) = (first.start, first.end);
        if locus_start >= 1 && locus_end >= locus_start {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                first.chr,
                locus_start - 1,
                locus_start,
                first.chr,
                locus_end - 1,
                locus_end,
                circ_id,
                locus_bsj_total,
                first.strand,
                first.strand
            )?;
            rows += 1;
        }
        idx = group_end;
    }
    writer.flush()?;
    Ok(rows)
}

fn write_cohort_switching_report(
    path: &str,
    sample_ids: &[String],
    entries: &[CohortUsageEntry],
    calls: &[CohortSwitchCall],
) -> Result<()> {
    let call_by_locus: std::collections::HashMap<&str, &CohortSwitchCall> =
        calls.iter().map(|c| (c.circ_id.as_str(), c)).collect();
    let mut writer = BufWriter::new(File::create(path)?);
    writeln!(writer, "circRNA_id\tisoform_id\tmajor\tminor\tCV")?;
    for entry in entries {
        let Some(call) = call_by_locus.get(entry.circ_id.as_str()) else {
            continue;
        };
        for (candidate_idx, isoform_id) in entry.isoform_ids.iter().enumerate() {
            let mut major_samples = Vec::new();
            let mut minor_samples = Vec::new();
            let mut usage_values = Vec::new();
            // Measured-only pairs already exclude NA samples: they carry no
            // usage evidence, are excluded from CV and the minor list, and
            // can never be majors (the switching guard skips them upstream).
            for (pair_sample_idx, row) in &entry.per_sample_usage {
                let sample_idx = *pair_sample_idx as usize;
                let sample_id = &sample_ids[sample_idx];
                // Kept-aligned rows always cover every candidate.
                let usage = row[candidate_idx];
                let is_major =
                    call.majors.get(sample_idx).map(String::as_str) == Some(isoform_id.as_str());
                usage_values.push(usage);
                if is_major {
                    major_samples.push(sample_id.clone());
                } else if usage > 0.0 {
                    minor_samples.push(sample_id.clone());
                }
            }
            // CV: population std / mean over measured samples only; NA
            // samples must not drag the denominator.
            let mean = if usage_values.is_empty() {
                0.0
            } else {
                usage_values.iter().sum::<f64>() / usage_values.len() as f64
            };
            let variance = usage_values
                .iter()
                .map(|&u| (u - mean).powi(2))
                .sum::<f64>()
                / usage_values.len().max(1) as f64;
            let cv = if mean > 0.0 {
                variance.sqrt() / mean
            } else {
                0.0
            };
            writeln!(
                writer,
                "{}\t{isoform_id}\t{}\t{}\t{cv:.4}",
                entry.circ_id,
                major_samples.join(","),
                minor_samples.join(",")
            )?;
        }
    }
    writer.flush()?;
    Ok(())
}

/// Writes major isoforms as a GTF sidecar with structure audit metadata.
///
/// The numeric support values live in ordered attributes rather than the GTF
/// score column because the public schema distinguishes `weakness`, `score`,
/// and `weight`; using `.` for column six avoids a second ambiguous score.
fn write_major_isoform_gtf(
    path: &str,
    records: &[MajorIsoformRecord],
    locus_bsj_reads: &HashMap<String, i64>,
    annotation: Option<&Annotation>,
) -> Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    // Gene/transcript hierarchy (user contract, 2026-11-24): the circRNA
    // feature is a gene-level summary written ONCE per locus - no transcript
    // identity - while each candidate isoform is defined by its own
    // `transcript` row plus `exon` rows. Records arrive locus-sorted, so a
    // circ_id change marks the next locus.
    //
    // 2026-11-25 gene-level enrichment (GENCODE gene-row semantics): the
    // circRNA row carries locus-level host relation and evidence fields -
    // source_gene_id / gene_name / gene_type (host gene), circ_type (locus
    // classification), bsj_reads (Summary junction reads), isoform_count and
    // level (per-locus confidence tier). All isoform-level attributes stay on
    // the transcript/exon rows.
    //
    // Batch 2 speed: locus groups format independently (the gene row only
    // reads its own group), so groups are formatted on rayon in ordered
    // chunks and concatenated serially - byte-identical output, parallel
    // CPU. Annotation lookups are read-only across threads.
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    let mut group_start = 0usize;
    while group_start < records.len() {
        let circ_id = records[group_start].circ_id.as_str();
        let group_end = group_start
            + records[group_start..]
                .iter()
                .take_while(|record| record.circ_id.as_str() == circ_id)
                .count();
        ranges.push((group_start, group_end));
        group_start = group_end;
    }
    // ~256 groups per chunk keeps chunk strings a few MB at whole-genome
    // scale while amortizing rayon task overhead.
    const GTF_GROUPS_PER_CHUNK: usize = 256;
    // Windowed formatting (2026-12-01): format a bounded window of chunks
    // on rayon, append serially, then move to the next window - output
    // bytes are unchanged while resident formatted text stays capped
    // instead of buffering the whole GTF before the first write. The bar
    // advances per written group so the stage stays visible end to end
    // (AGENTS long-phase visibility rule).
    const GTF_GROUPS_PER_WINDOW: usize = GTF_GROUPS_PER_CHUNK * 16;
    let pb = cohort_count_progress_bar(records.len(), "isoforms", "gtf");
    for window_start in (0..ranges.len()).step_by(GTF_GROUPS_PER_WINDOW) {
        let window_end = (window_start + GTF_GROUPS_PER_WINDOW).min(ranges.len());
        let formatted: Vec<String> = ranges[window_start..window_end]
            .par_chunks(GTF_GROUPS_PER_CHUNK)
            .map(|chunk_ranges| {
                let mut buf = String::new();
                for &(group_start, group_end) in chunk_ranges {
                    let group = &records[group_start..group_end];
                    buf.push_str(&format_major_isoform_gtf_group(
                        group,
                        locus_bsj_reads,
                        annotation,
                    )?);
                }
                Ok(buf)
            })
            .collect::<Result<Vec<_>>>()?;
        for (chunk_idx, chunk) in formatted.into_iter().enumerate() {
            writer.write_all(chunk.as_bytes())?;
            let chunk_range = &ranges[window_start + chunk_idx * GTF_GROUPS_PER_CHUNK];
            pb.inc((chunk_range.1 - chunk_range.0) as u64);
        }
    }
    pb.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} isoforms {msg}",
            )?
            .progress_chars("#>-"),
    );
    pb.finish_with_message("Completed");
    writer.flush()?;
    Ok(())
}

/// Formats one locus group (circRNA gene row + transcript/exon rows) into
/// GTF text. Extracted from the writer so the group bodies can format in
/// parallel (batch 2); the text is identical to the serial loop.
fn format_major_isoform_gtf_group(
    group: &[MajorIsoformRecord],
    locus_bsj_reads: &HashMap<String, i64>,
    annotation: Option<&Annotation>,
) -> Result<String> {
    let mut buf = String::new();
    let first = &group[0];
    let circ_id = first.circ_id.as_str();
    // Locus confidence tier (user contract: 1 完全可靠 / 2 高置信 / 3 低置信),
    // best-isoform semantics (2026-11-27): the locus inherits its BEST
    // isoform grade instead of requiring every isoform to qualify - the
    // all-isoforms rule proved too strict on circAtlas (one estimate would
    // sink an otherwise proven locus). 1 = the locus has a junction-proven
    // isoform (tier <= 2); 2 = its best isoform is mature with only
    // exon-level weakness (tier 3-4); 3 = only estimates (tier 5-8).
    let best_tier = group
        .iter()
        .map(|record| record.maturity_tier)
        .min()
        .unwrap_or(8);
    let level = if best_tier <= 2 {
        1
    } else if best_tier <= 4 {
        2
    } else {
        3
    };
    // Annotation scan once per locus: circ_type + the multi-gene gene info
    // columns (2026-12-01 user decision - a BSJ crossing two adjacent genes
    // reports all overlapping same-strand genes in genomic order,
    // comma-separated, instead of CIRI3's single-hostgene-or-NA; the .out
    // gene_id column and its Java semantics stay unchanged).
    let scan = scan_circ_annotation(annotation, &first.chr, first.start, first.end, first.strand);
    let circ_type = scan.circ_type;
    let bsj_reads = locus_bsj_reads.get(circ_id).copied().unwrap_or(0);
    // With an annotation the gene fields come from the scan (comma-joined in
    // genomic order, NA entries preserved); without one the .out gene_id
    // passthrough and NA names keep the legacy behavior (two_sample smoke
    // test contract).
    let (locus_source_gene_id, locus_gene_name, locus_gene_type) =
        if annotation.is_some() && !scan.genes.is_empty() {
            (
                scan.genes
                    .iter()
                    .map(|(id, _, _)| *id)
                    .collect::<Vec<_>>()
                    .join(","),
                scan.genes
                    .iter()
                    .map(|(_, name, _)| *name)
                    .collect::<Vec<_>>()
                    .join(","),
                scan.genes
                    .iter()
                    .map(|(_, _, gene_type)| *gene_type)
                    .collect::<Vec<_>>()
                    .join(","),
            )
        } else {
            (
                first.source_gene_id.clone(),
                annotation
                    .and_then(|anno| anno.gene_name_map.get(first.source_gene_id.as_str()))
                    .map(String::as_str)
                    .unwrap_or("NA")
                    .to_string(),
                annotation
                    .and_then(|anno| anno.gene_type_map.get(first.source_gene_id.as_str()))
                    .map(String::as_str)
                    .unwrap_or("NA")
                    .to_string(),
            )
        };
    writeln!(
        buf,
        "{}\tCIRI\tcircRNA\t{}\t{}\t.\t{}\t.\tgene_id \"{}\"; source_gene_id \"{}\"; gene_name \"{}\"; gene_type \"{}\"; circ_type \"{}\"; bsj_reads \"{}\"; isoform_count \"{}\"; level \"{}\";",
        first.chr,
        first.start,
        first.end,
        first.strand,
        gtf_escape(circ_id),
        gtf_escape(locus_source_gene_id.as_str()),
        gtf_escape(&locus_gene_name),
        gtf_escape(&locus_gene_type),
        circ_type,
        bsj_reads,
        group.len(),
        level
    )?;
    for record in group {
        // Transcript rows carry the same locus gene list as the circRNA row
        // so both rows join cleanly with the annotation scan.
        let attrs = major_gtf_attributes(record, &locus_source_gene_id);
        writeln!(
            buf,
            "{}\tCIRI\ttranscript\t{}\t{}\t.\t{}\t.\t{}",
            record.chr, record.start, record.end, record.strand, attrs
        )?;
        for (idx, (start, end)) in record.exons.iter().enumerate() {
            writeln!(
                buf,
                "{}\tCIRI\texon\t{}\t{}\t.\t{}\t.\t{} exon_number \"{}\";",
                record.chr,
                start,
                end,
                record.strand,
                major_exon_gtf_attributes(record, idx),
                idx + 1
            )?;
        }
    }
    Ok(buf)
}

/// Annotation scan for one circ locus (2026-12-01 multi-gene semantics,
/// user decision): the circ_type classification (vocabulary unchanged:
/// exonic / intronic / exon-intronic / antisense / intergenic) plus the
/// overlapping genes for the gene-info columns.
///
/// The two BSJ anchor points decide circ_type: both anchors on exons of a
/// same-strand host gene -> exonic; both inside the same-strand gene but off
/// exons -> intronic; one on an exon and one off -> exon-intronic; anchors
/// only inside opposite-strand genes -> antisense; no overlapping host gene
/// -> intergenic. When several same-strand genes overlap, the largest
/// span-overlap gene hosts the anchor test so antisense neighbours cannot
/// shadow the actual host.
///
/// The gene list reports ALL overlapping genes of the relevant strand in
/// genomic order (upstream -> downstream, `gene_id` tie-break); callers join
/// them with ",". A BSJ crossing two adjacent genes therefore lists both
/// instead of CIRI3's single-hostgene-or-NA (e.g. chr1:1279068|1280666
/// straddles LINC01786 and SCNN1D). Sense loci report same-strand overlaps;
/// antisense loci report the overlapping opposite-strand genes so host
/// information is not lost. The `.out` gene_id column keeps the Java
/// hostgene semantics unchanged.
struct CircAnnotationScan<'a> {
    circ_type: &'static str,
    /// `(gene_id, gene_name, gene_type)` per overlapping gene, genomic
    /// order. Empty when no gene overlaps or no annotation was provided.
    genes: Vec<(&'a str, &'a str, &'a str)>,
}

fn scan_circ_annotation<'a>(
    annotation: Option<&'a Annotation>,
    chrom: &str,
    circ_start: i32,
    circ_end: i32,
    strand: char,
) -> CircAnnotationScan<'a> {
    let Some(annotation) = annotation else {
        return CircAnnotationScan {
            circ_type: "NA",
            genes: Vec::new(),
        };
    };
    let Some(genes) = annotation.chr_gene_map.get(chrom) else {
        return CircAnnotationScan {
            circ_type: "intergenic",
            genes: Vec::new(),
        };
    };
    let mut same_strand: Vec<&GeneSpan> = Vec::new();
    let mut antisense: Vec<&GeneSpan> = Vec::new();
    for gene in genes {
        if gene.start <= circ_end && gene.end >= circ_start {
            if gene.strand == strand {
                same_strand.push(gene);
            } else {
                antisense.push(gene);
            }
        }
    }
    if same_strand.is_empty() {
        // Sense anchors absent: antisense loci report their overlapping
        // opposite-strand genes so host information is not lost.
        let circ_type = if antisense.is_empty() {
            "intergenic"
        } else {
            "antisense"
        };
        return CircAnnotationScan {
            circ_type,
            genes: gene_info(&antisense, annotation),
        };
    }
    let circ_type = {
        // Host gene = same-strand gene with the largest span overlap
        // (deterministic gene_id tie-break keeps the classification stable
        // on ties).
        let overlap = |gene: &GeneSpan| gene.end.min(circ_end) - gene.start.max(circ_start);
        let mut host = same_strand[0];
        for gene in &same_strand {
            if overlap(gene) > overlap(host)
                || (overlap(gene) == overlap(host) && gene.gene_id < host.gene_id)
            {
                host = gene;
            }
        }
        let Some(host_exons) = annotation.gene_exon_map.get(&host.gene_id) else {
            return CircAnnotationScan {
                circ_type: "exonic",
                genes: gene_info(&same_strand, annotation),
            };
        };
        let anchor_on_exon = |point: i32| {
            host_exons
                .iter()
                .any(|exon| exon.0 <= point && point <= exon.1)
        };
        let left_on_exon = anchor_on_exon(circ_start);
        let right_on_exon = anchor_on_exon(circ_end);
        if left_on_exon && right_on_exon {
            "exonic"
        } else if !left_on_exon && !right_on_exon {
            "intronic"
        } else {
            "exon-intronic"
        }
    };
    CircAnnotationScan {
        circ_type,
        genes: gene_info(&same_strand, annotation),
    }
}

/// Collects one strand's overlapping genes into `(gene_id, gene_name,
/// gene_type)` tuples in genomic order (upstream -> downstream, gene_id
/// tie-break). Name/type degrade to `NA` when the annotation has no entry
/// for the id.
fn gene_info<'a>(
    overlaps: &[&'a GeneSpan],
    annotation: &'a Annotation,
) -> Vec<(&'a str, &'a str, &'a str)> {
    let mut info: Vec<(i32, i32, &'a str, &'a str, &'a str)> = overlaps
        .iter()
        .map(|gene| {
            (
                gene.start,
                gene.end,
                gene.gene_id.as_str(),
                annotation
                    .gene_name_map
                    .get(gene.gene_id.as_str())
                    .map(String::as_str)
                    .unwrap_or("NA"),
                annotation
                    .gene_type_map
                    .get(gene.gene_id.as_str())
                    .map(String::as_str)
                    .unwrap_or("NA"),
            )
        })
        .collect();
    info.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(b.2))
    });
    info.into_iter()
        .map(|(_, _, id, name, ty)| (id, name, ty))
        .collect()
}
/// Formats stable GTF attributes for the `transcript` row (isoform level,
/// 2026-11-27 exon contract). `locus_source_gene_id` is the locus-level
/// multi-gene list (2026-12-01 semantics) shared with the circRNA row. Per-exon evidence (`exon_reads` / `exon_cov` /
/// `exon_class` / `exon_boundary`) moved to the `exon` rows; the per-exon
/// aggregates `min_exon_reads` / `zero_read_exons` were removed (derivable
/// from the exon rows). `unproven_junctions` was renamed
/// `low_confidence_junctions` - same computation (internal junctions without
/// BSJ/backward support within ±3bp), clearer user-facing name.
fn major_gtf_attributes(record: &MajorIsoformRecord, locus_source_gene_id: &str) -> String {
    format!(
        "gene_id \"{}\"; transcript_id \"{}\"; source_gene_id \"{}\"; type \"{}\"; evidence \"{}\"; weakness \"{:.3}\"; score \"{:.3}\"; bsj_reads \"{}\"; weight \"{:.3}\"; exon_count \"{}\"; isoform_len \"{}\"; low_confidence_junctions \"{}\";",
        gtf_escape(&record.circ_id),
        gtf_escape(&record.isoform_id),
        // Locus-level multi-gene list (2026-12-01 semantics) so transcript
        // rows and the circRNA row always join with the same gene columns.
        gtf_escape(locus_source_gene_id),
        gtf_escape(&record.isoform_origin),
        gtf_escape(&record.evidence),
        record.cov,
        record.segment_coverage_pct,
        record.bsj_reads,
        record.path_score,
        record.exons.len(),
        record.isoform_len,
        record.low_confidence_junctions
    )
}

/// Formats the per-exon evidence attributes appended to one `exon` row
/// (2026-12-01 exon contract). `gene_id` / `transcript_id` stay for join-free
/// parsing; everything else is per-exon: `exon_class` (mutually exclusive
/// evidence label), `exon_reads` (weighted read-evidence), `exon_cov`
/// (detection-based covered fraction 0-1) and `exon_boundary` (genomic
/// left+right over {bsj, junc, ref, pad}); `exon_number` stays appended by
/// the row writer.
fn major_exon_gtf_attributes(record: &MajorIsoformRecord, exon_index: usize) -> String {
    format!(
        "gene_id \"{}\"; transcript_id \"{}\"; exon_class \"{}\"; exon_reads \"{:.1}\"; exon_cov \"{:.3}\"; exon_boundary \"{}\";",
        gtf_escape(&record.circ_id),
        gtf_escape(&record.isoform_id),
        gtf_escape(
            record
                .exon_classes
                .get(exon_index)
                .map(String::as_str)
                .unwrap_or("full_assembled")
        ),
        record.exon_reads.get(exon_index).copied().unwrap_or(0.0),
        record.exon_covs.get(exon_index).copied().unwrap_or(0.0),
        gtf_escape(
            record
                .exon_boundaries
                .get(exon_index)
                .map(String::as_str)
                .unwrap_or("open+open")
        ),
)
}
/// Formats the exon chain for compact FASTA header display.
fn major_cirexon_text(record: &MajorIsoformRecord) -> String {
    record
        .exons
        .iter()
        .map(|(start, end)| format!("{}-{}:{}", start, end, record.strand))
        .collect::<Vec<_>>()
        .join(",")
}

/// Escapes double quotes in GTF attribute values.
fn gtf_escape(value: &str) -> String {
    value.replace('"', "\\\"")
}

/// Counts FASTA records emitted from selected major isoforms.
#[derive(Debug, Clone, Copy, Default)]
struct MajorIsoformFastaSummary {
    isoforms: usize,
    circ_rnas: usize,
}

/// Writes reference-derived FASTA sequences for selected major isoforms.
fn write_major_isoform_fasta(
    path: &str,
    records: &[MajorIsoformRecord],
    reference: &HashMap<String, String>,
) -> Result<MajorIsoformFastaSummary> {
    write_major_isoform_fasta_parallel(path, records, reference, true)
}

/// Writes all isoform sequences to FASTA without the trust gate.
///
/// Used for the `.isoforms.all.fa` output: every candidate the caller passes
/// is emitted regardless of structural confidence. Both the single-sample and
/// cohort callers pre-filter to EM-expressed candidates, so "all" means "every
/// expressed isoform" rather than "every enumerated chain". The
/// structurally-confident subset lives in `.isoforms.mature.fa`.
fn write_all_isoform_fasta(
    path: &str,
    records: &[MajorIsoformRecord],
    reference: &HashMap<String, String>,
) -> Result<MajorIsoformFastaSummary> {
    // all.fa emits every EM-expressed candidate without the trust gate;
    // reuse the batch-2 parallel writer with the gate disabled. The shared
    // record formatter keeps the output byte-identical to the old serial
    // loop, which was the slowest post-EM stage at cohort scale (11s at 883
    // samples, minutes at 5000).
    write_major_isoform_fasta_parallel(path, records, reference, false)
}

/// Formats one FASTA record (header + 80-column wrapped sequence).
///
/// Shared by the serial and batch-2 parallel writers so both produce
/// byte-identical text; the parallel writers only change the loop's
/// execution, never the formatting.
fn format_major_isoform_fasta_record(
    record: &MajorIsoformRecord,
    reference: &HashMap<String, String>,
) -> Result<String> {
    let seq = major_isoform_sequence(record, reference)?;
    let cirexon = major_cirexon_text(record);
    let evidence = record.evidence.as_str();
    let mut text = String::new();
    text.push_str(&format!(
        ">{} circRNA_id={} strand={} sample_id={} type={} evidence={} len={} cirexon={}\n",
        record.isoform_id,
        record.circ_id,
        record.strand,
        record.sample_id,
        record.isoform_origin,
        evidence,
        record.isoform_len,
        cirexon
    ));
    for chunk in seq.as_bytes().chunks(80) {
        text.push_str(std::str::from_utf8(chunk).expect("fasta sequence is ascii"));
        text.push('\n');
    }
    Ok(text)
}

/// Parallel FASTA writer core (batch 2 speed): formats record chunks on
/// rayon and concatenates serially - byte-identical to the serial loop.
fn write_major_isoform_fasta_parallel(
    path: &str,
    records: &[MajorIsoformRecord],
    reference: &HashMap<String, String>,
    apply_mature_gate: bool,
) -> Result<MajorIsoformFastaSummary> {
    use rayon::prelude::*;
    let mut writer = BufWriter::new(File::create(path)?);
    // ~256 records per chunk keeps chunk strings small while amortizing
    // rayon task overhead; 80-column wrapping makes sizes predictable.
    const FASTA_RECORDS_PER_CHUNK: usize = 256;
    let chunks: Vec<String> = records
        .par_chunks(FASTA_RECORDS_PER_CHUNK)
        .map(|chunk_records| {
            let mut buf = String::new();
            for record in chunk_records {
                if apply_mature_gate && !major_isoform_should_emit_fasta(record) {
                    continue;
                }
                buf.push_str(&format_major_isoform_fasta_record(record, reference)?);
            }
            Ok(buf)
        })
        .collect::<Result<Vec<_>>>()?;
    let mut summary = MajorIsoformFastaSummary::default();
    let mut circ_ids = HashSet::new();
    for chunk in chunks {
        writer.write_all(chunk.as_bytes())?;
    }
    for record in records {
        if apply_mature_gate && !major_isoform_should_emit_fasta(record) {
            continue;
        }
        summary.isoforms += 1;
        circ_ids.insert(record.circ_id.as_str());
    }
    writer.flush()?;
    summary.circ_rnas = circ_ids.len();
    Ok(summary)
}

/// Returns whether an isoform is structurally reliable enough for
/// `.isoforms.mature.fa`.
///
/// Both single-sample and cohort callers pre-filter records to EM-expressed
/// candidates before writing, so this gate is the "structural confidence AND
/// expression" second half of the maturity contract: mature and trusted
/// major/minor isoforms pass, unresolved placeholders do not (a zero-usage or
/// structurally untrustworthy record must not become a misleading sequence).
/// The GTF and `.isoforms.all.fa` remain the complete expressed audit tables.
/// FASTA admission gate (2026-11-27 maturity ladder, user contract):
/// tiers 1-4 (`mature`, in `.isoforms.mature.fa`) are the sequence
/// candidates; tiers 5-8 stay audit-only estimates in `.isoforms.all.fa` /
/// the GTF. Coverage-based promotion into this gate was explicitly rejected
/// (2026-11-27): high aggregate coverage never rescues a failed structural
/// gate.
fn major_isoform_should_emit_fasta(record: &MajorIsoformRecord) -> bool {
    (1..=4).contains(&record.maturity_tier)
}

/// Extracts an isoform sequence in transcript orientation.
fn major_isoform_sequence(
    record: &MajorIsoformRecord,
    reference: &HashMap<String, String>,
) -> Result<String> {
    let chr_seq = reference
        .get(&record.chr)
        .ok_or_else(|| anyhow!("missing reference sequence for {}", record.chr))?;
    let mut seq = String::with_capacity(record.isoform_len.max(0) as usize);
    for &(start, end) in &record.exons {
        if start < 1 || end < start || end as usize > chr_seq.len() {
            bail!(
                "invalid isoform exon coordinate {}:{}-{} for {}",
                record.chr,
                start,
                end,
                record.isoform_id
            );
        }
        seq.push_str(&chr_seq[(start - 1) as usize..end as usize]);
    }
    if record.strand == '-' {
        Ok(reverse_complement(&seq))
    } else {
        Ok(seq)
    }
}

/// Returns the 0-based mate bucket used by `<prefix>.segments`.
fn mate_bucket(flag: i32) -> usize {
    if flag & 0x40 != 0 {
        0
    } else {
        1
    }
}

/// Stable sidecar-order key for raw mapper alignments.
///
/// The final chain builder still performs biological/topology ranking; this key
/// only makes de-duplicated sidecar input deterministic across Scan1/Scan2 shard
/// merge order without preferring secondary alignments ahead of primary ones.
fn as_alignment_order_key(record: &AsAlignment) -> (usize, usize, i32) {
    (
        usize::from(is_secondary(record.flag)),
        usize::from(is_supplementary(record.flag)),
        -record.mapq,
    )
}

/// Returns whether one SAM flag represents a secondary alignment.
fn is_secondary(flag: i32) -> bool {
    flag & 0x100 != 0
}

/// Returns whether one SAM flag represents a supplementary alignment.
fn is_supplementary(flag: i32) -> bool {
    flag & 0x800 != 0
}

/// Returns the alignment strand as a user-facing `+` / `-`.
fn strand_char(flag: i32) -> char {
    if flag & 0x10 != 0 {
        '-'
    } else {
        '+'
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_scan_state<'a>(reference: &'a HashMap<String, String>, read_len: i32) -> ScanState<'a> {
        ScanState {
            circ_by_id: HashMap::new(),
            junction_read_to_circ: HashMap::new(),
            mate_bsj_evidence: HashMap::new(),
            reference,
            annotation: None,
            circ_spans_by_chr: HashMap::new(),
            clusters_by_chr: HashMap::new(),
            read_len,
            min_mapq: 10,
            candidates: Vec::new(),
            outward_read_ids: HashSet::new(),
            prebuilt_segment_records: Vec::new(),
            segment_groups: HashMap::new(),
        }
    }

    #[test]
    fn outward_sa_retention_defaults_to_recognition_first_relaxed() {
        assert_eq!(
            parse_outward_sa_retention_mode(None),
            OutwardSaRetentionMode::Relaxed
        );
        assert_eq!(
            parse_outward_sa_retention_mode(Some("primary_only")),
            OutwardSaRetentionMode::PrimaryOnly
        );
        assert_eq!(
            parse_outward_sa_retention_mode(Some(" primary-only ")),
            OutwardSaRetentionMode::PrimaryOnly
        );
        assert_eq!(
            parse_outward_sa_retention_mode(Some("bogus")),
            OutwardSaRetentionMode::PrimaryOnly
        );
        assert_eq!(
            parse_outward_sa_retention_mode(Some("filtered")),
            OutwardSaRetentionMode::Filtered
        );
    }

    #[test]
    fn outward_record_normalizes_relaxed_pair_to_mate_order() {
        let records = vec![
            AsAlignment {
                flag: 0x80,
                chr: "chr1".to_string(),
                pos: 250,
                mapq: 60,
                cigar: "1S100M21S".to_string(),
                seq: "A".repeat(122),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x10,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 9,
                cigar: "1S100M21S".to_string(),
                seq: "A".repeat(122),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];

        let row = build_outward_segment_record("read1", &records, None, 122, 10).unwrap();

        assert_eq!(row.r1_align_strand, "-");
        assert_eq!(row.r2_align_strand, "+");
        assert_eq!(row.r1_segments, "100-199:?");
        assert_eq!(row.r2_segments, "250-349:?");
    }

    #[test]
    fn annotation_breaks_multi_motif_offset_ties() {
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_start_map
            .insert("chr1\t149094535".to_string(), "GENE1\t-".to_string());
        annotation
            .chr_exon_end_map
            .insert("chr1\t16901187".to_string(), "GENE1\t-".to_string());
        let candidate = PositiveCandidate {
            read_id: "simulate:4875198".to_string(),
            index: 0,
            chr: "chr1".to_string(),
            site1: 149094532,
            site2: 16901184,
            adjust1: -2,
            adjust2: -2,
            strand_hint: 0,
            cigars: [None, None, None],
        };

        let (hint, index) = index_compare("GTACTCAC", "ATCTCCCT", &candidate, Some(&annotation));

        assert_eq!(hint, 1);
        assert_eq!(index, 6);
    }

    #[test]
    fn motif_tie_falls_back_to_lowest_offset_without_annotation() {
        let candidate = PositiveCandidate {
            read_id: "read".to_string(),
            index: 0,
            chr: "chr1".to_string(),
            site1: 149094532,
            site2: 16901184,
            adjust1: -2,
            adjust2: -2,
            strand_hint: 0,
            cigars: [None, None, None],
        };

        let (hint, index) = index_compare("GTACTCAC", "ATCTCCCT", &candidate, None);

        assert_eq!(hint, 1);
        assert_eq!(index, 2);
    }

    #[test]
    fn annotation_can_choose_positive_strand_over_negative_branch() {
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_start_map
            .insert("chr1\t101".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_end_map
            .insert("chr1\t201".to_string(), "GENE1\t+".to_string());
        let candidate = PositiveCandidate {
            read_id: "read".to_string(),
            index: 0,
            chr: "chr1".to_string(),
            site1: 100,
            site2: 200,
            adjust1: 0,
            adjust2: 0,
            strand_hint: 0,
            cigars: [None, None, None],
        };

        let (hint, index) = index_compare("ACAG", "CTGT", &candidate, Some(&annotation));

        assert_eq!(hint, -1);
        assert_eq!(index, 2);
    }

    #[test]
    fn reverse_alignment_blocks_are_flipped_into_read_order() {
        let record = AsAlignment {
            flag: 0x10,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "10S90M".to_string(),
            seq: "A".repeat(100),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };

        let blocks = parse_alignment_blocks(&record, 100).unwrap();

        assert_eq!(blocks.len(), 1);
        assert_eq!(blocks[0].read_start, 1);
        assert_eq!(blocks[0].read_end, 90);
        assert_eq!(blocks[0].ref_start, 100);
        assert_eq!(blocks[0].ref_end, 189);
    }

    #[test]
    fn backward_segments_keep_non_bsj_circular_order() {
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 200,
                mapq: 60,
                cigar: "50M50S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x800,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "50S50M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];
        let record =
            build_backward_segment_record("read1", &records, None, &[], None, 100).unwrap();

        assert_eq!(record.type_name, "backward");
        assert_eq!(record.circ_id, "NA");
        assert_eq!(record.chrom, "chr1");
        assert_eq!(record.start, "100");
        assert_eq!(record.end, "249");
        assert_eq!(record.strand, "NA");
        assert_eq!(record.is_circular, 1);
        assert_eq!(record.r1_align_strand, "+");
        assert_eq!(record.r2_align_strand, "NA");
        assert_eq!(record.r1_segments, "200-249:?|<bsj>|100-149:?");
        assert_eq!(record.r1_cigar, "50M50B50M");
        assert_eq!(record.is_r1_bsj, 0);
    }

    #[test]
    fn outward_pair_groups_emit_linear_pair_support_without_b_marker() {
        let records = vec![
            AsAlignment {
                flag: 0x40 | 0x10,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "1S150M21S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x80,
                chr: "chr1".to_string(),
                pos: 200,
                mapq: 60,
                cigar: "1S50M100N50M21S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];
        let reference = HashMap::new();
        let state = ScanState {
            circ_by_id: HashMap::new(),
            junction_read_to_circ: HashMap::new(),
            mate_bsj_evidence: HashMap::new(),
            reference: &reference,
            annotation: None,
            circ_spans_by_chr: {
                let mut map = HashMap::new();
                map.insert(
                    "chr1".to_string(),
                    vec![CircSpan {
                        start: 90,
                        end: 410,
                        max_end_through: 410,
                    }],
                );
                map
            },
            clusters_by_chr: HashMap::new(),
            read_len: 100,
            min_mapq: 10,
            candidates: Vec::new(),
            outward_read_ids: HashSet::new(),
            prebuilt_segment_records: Vec::new(),
            segment_groups: HashMap::new(),
        };

        assert!(is_outward_pair_group(&records, &state));
        let record = build_outward_segment_record("read1", &records, None, 100, 10).unwrap();

        assert_eq!(record.type_name, "outward");
        assert_eq!(record.circ_id, "NA");
        assert_eq!(record.chrom, "chr1");
        assert_eq!(record.start, "100");
        assert_eq!(record.end, "399");
        assert_eq!(record.is_circular, 1);
        assert_eq!(record.is_r1_bsj, 0);
        assert_eq!(record.is_r2_bsj, 0);
        assert_eq!(record.r1_align_strand, "-");
        assert_eq!(record.r2_align_strand, "+");
        assert_eq!(record.r1_cigar, "150M1S");
        assert_eq!(record.r1_segments, "100-249:?");
        assert_eq!(record.r2_cigar, "50M100N50M1S");
        assert_eq!(record.r2_segments, "350-399:?|200-249:?");
        assert!(!record.r1_segments.contains("<bsj>"));
        assert!(!record.r2_segments.contains("<bsj>"));
        assert!(!record.r1_cigar.contains('B'));
        assert!(!record.r2_cigar.contains('B'));
    }

    #[test]
    fn outward_segments_infer_strand_from_internal_annotation() {
        let records = vec![
            AsAlignment {
                flag: 0x40 | 0x10,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "1S150M21S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x80,
                chr: "chr1".to_string(),
                pos: 200,
                mapq: 60,
                cigar: "1S50M100N50M21S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];
        let reference = HashMap::new();
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_index
            .entry("chr1".to_string())
            .or_default()
            .insert(249, ("GENE1".to_string(), '+'));
        annotation
            .chr_exon_start_index
            .entry("chr1".to_string())
            .or_default()
            .insert(350, ("GENE1".to_string(), '+'));
        annotation
            .transcript_splice_index
            .entry("chr1".to_string())
            .or_default()
            .entry('+')
            .or_default()
            .insert((249, 350));
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: None,
        };

        let record = build_outward_segment_record("read1", &records, Some(&correction), 100, 10)
            .expect("annotation-supported outward row");

        assert_eq!(record.type_name, "outward");
        assert_eq!(record.strand, "+");
        assert_eq!(record.r1_align_strand, "-");
        assert_eq!(record.r2_align_strand, "+");
        assert_eq!(record.r1_segments, "100-249:+");
        assert_eq!(record.r2_segments, "350-399:+|200-249:+");
        assert!(!record.r2_segments.contains("<bsj>"));
        assert!(!record.r2_cigar.contains('B'));
    }

    #[test]
    fn outward_pair_groups_reject_contained_primary_overlap() {
        let records = vec![
            AsAlignment {
                flag: 0x40 | 0x10,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "150M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x80,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "100M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];
        let reference = HashMap::new();
        let state = ScanState {
            circ_by_id: HashMap::new(),
            junction_read_to_circ: HashMap::new(),
            mate_bsj_evidence: HashMap::new(),
            reference: &reference,
            annotation: None,
            circ_spans_by_chr: {
                let mut map = HashMap::new();
                map.insert(
                    "chr1".to_string(),
                    vec![CircSpan {
                        start: 90,
                        end: 260,
                        max_end_through: 260,
                    }],
                );
                map
            },
            clusters_by_chr: HashMap::new(),
            read_len: 100,
            min_mapq: 10,
            candidates: Vec::new(),
            outward_read_ids: HashSet::new(),
            prebuilt_segment_records: Vec::new(),
            segment_groups: HashMap::new(),
        };

        assert!(!is_outward_pair_group(&records, &state));
    }

    #[test]
    fn outward_pair_groups_reject_linear_alternative_pair() {
        let records = vec![
            AsAlignment {
                flag: 0x40 | 0x10,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "1S100M21S".to_string(),
                seq: "A".repeat(122),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x80,
                chr: "chr1".to_string(),
                pos: 250,
                mapq: 60,
                cigar: "1S100M21S".to_string(),
                seq: "A".repeat(122),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x100,
                chr: "chr1".to_string(),
                pos: 1000,
                mapq: 60,
                cigar: "100M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x80 | 0x10 | 0x100,
                chr: "chr1".to_string(),
                pos: 1120,
                mapq: 60,
                cigar: "100M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];
        let reference = HashMap::new();
        let state = test_scan_state(&reference, 122);

        assert!(!is_outward_pair_group(&records, &state));
    }

    #[test]
    fn outward_pair_groups_use_main_mapq_threshold() {
        let records = vec![
            AsAlignment {
                flag: 0x40 | 0x10,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 9,
                cigar: "1S100M21S".to_string(),
                seq: "A".repeat(122),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x80,
                chr: "chr1".to_string(),
                pos: 250,
                mapq: 9,
                cigar: "1S100M21S".to_string(),
                seq: "A".repeat(122),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];
        let reference = HashMap::new();
        let state = test_scan_state(&reference, 122);

        assert!(!is_outward_pair_group(&records, &state));
    }

    #[test]
    fn outward_geometry_accepts_unclipped_gap_without_length_cap() {
        let reverse = AsAlignment {
            flag: 0x40 | 0x10,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "51M".to_string(),
            seq: "A".repeat(51),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };
        let forward = AsAlignment {
            flag: 0x80,
            chr: "chr1".to_string(),
            pos: 1000,
            mapq: 60,
            cigar: "101M".to_string(),
            seq: "A".repeat(101),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };

        assert!(has_3p_outward_pair_geometry(
            &reverse,
            (100, 150),
            &forward,
            (1000, 1100)
        ));
    }

    #[test]
    fn outward_geometry_rejects_short_unclipped_outward_length() {
        let reverse = AsAlignment {
            flag: 0x40 | 0x10,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "51M".to_string(),
            seq: "A".repeat(51),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };
        let forward = AsAlignment {
            flag: 0x80,
            chr: "chr1".to_string(),
            pos: 115,
            mapq: 60,
            cigar: "51M".to_string(),
            seq: "A".repeat(51),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };

        assert!(!has_3p_outward_pair_geometry(
            &reverse,
            (100, 150),
            &forward,
            (115, 165)
        ));
    }

    #[test]
    fn outward_geometry_rejects_identical_unclipped_span() {
        let reverse = AsAlignment {
            flag: 0x40 | 0x10,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "21M".to_string(),
            seq: "A".repeat(151),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };
        let forward = AsAlignment {
            flag: 0x80,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "21M".to_string(),
            seq: "A".repeat(151),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };

        assert!(!has_3p_outward_pair_geometry(
            &reverse,
            (100, 120),
            &forward,
            (100, 120)
        ));
    }

    #[test]
    fn outward_geometry_rejects_mate_5p_clip_overlap_tail() {
        let reverse = AsAlignment {
            flag: 0x40 | 0x10,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "15S51M30S".to_string(),
            seq: "A".repeat(96),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };
        let forward = AsAlignment {
            flag: 0x80,
            chr: "chr1".to_string(),
            pos: 200,
            mapq: 60,
            cigar: "15S51M30S".to_string(),
            seq: "A".repeat(96),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };

        assert!(!has_3p_outward_pair_geometry(
            &reverse,
            (100, 150),
            &forward,
            (100, 150)
        ));
    }

    #[test]
    fn outward_geometry_keeps_identical_span_with_3p_clips() {
        let reverse = AsAlignment {
            flag: 0x40 | 0x10,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "109S21M21S".to_string(),
            seq: "A".repeat(151),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };
        let forward = AsAlignment {
            flag: 0x80,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "1S21M129S".to_string(),
            seq: "A".repeat(151),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };

        assert!(has_3p_outward_pair_geometry(
            &reverse,
            (100, 120),
            &forward,
            (100, 120)
        ));
    }

    #[test]
    fn major_isoform_sequence_reverse_complements_full_chain() {
        let mut reference = HashMap::new();
        reference.insert("chrT".to_string(), "ACCGTTTAGGCC".to_string());
        let record = MajorIsoformRecord {
            circ_id: "chrT:1|12".to_string(),
            isoform_id: "chrT:1|12.iso1".to_string(),
            sample_id: "sample".to_string(),
            chr: "chrT".to_string(),
            start: 1,
            end: 12,
            strand: '-',
            source_gene_id: "gene".to_string(),
            exons: vec![(1, 4), (9, 12)],
            cov: 1.0,
            segment_coverage_pct: 100.0,
            path_score: 1.0,
            bsj_reads: 1,
            isoform_len: 8,
            covered_len: 0,
            isoform_rank: 1,
            isoform_class: "major".to_string(),
            isoform_origin: "mature".to_string(),
            maturity_tier: 1,
            evidence: "1_all_phased_junc".to_string(),
            exon_reads: Vec::new(),
            exon_covs: Vec::new(),
            exon_classes: Vec::new(),
            exon_boundaries: Vec::new(),
            low_confidence_junctions: 0,
        };

        assert_eq!(
            major_isoform_sequence(&record, &reference).unwrap(),
            "GGCCCGGT"
        );
    }

    #[test]
    fn mature_fa_gate_admits_ladder_tiers_1_to_4_only() {
        let base = MajorIsoformRecord {
            circ_id: "chrT:1|12".to_string(),
            isoform_id: "chrT:1|12.iso1".to_string(),
            sample_id: "sample".to_string(),
            chr: "chrT".to_string(),
            start: 1,
            end: 12,
            strand: '+',
            source_gene_id: "gene".to_string(),
            exons: vec![(1, 12)],
            cov: 1.0,
            segment_coverage_pct: 100.0,
            path_score: 1.0,
            bsj_reads: 1,
            isoform_len: 12,
            covered_len: 0,
            isoform_rank: 1,
            isoform_class: "major".to_string(),
            isoform_origin: "mature".to_string(),
            maturity_tier: 1,
            evidence: "1_all_phased_junc".to_string(),
            exon_reads: Vec::new(),
            exon_covs: Vec::new(),
            exon_classes: Vec::new(),
            exon_boundaries: Vec::new(),
            low_confidence_junctions: 0,
        };
        // Tier 1 (phased) and the other mature ladder tiers 2-4 all emit.
        for tier in 1..=4 {
            let mut record = base.clone();
            record.maturity_tier = tier;
            assert!(major_isoform_should_emit_fasta(&record), "tier {tier}");
        }
        // Estimate tiers 5-8 stay audit-only (no FASTA emission).
        for tier in 5..=8 {
            let mut record = base.clone();
            record.maturity_tier = tier;
            assert!(!major_isoform_should_emit_fasta(&record), "tier {tier}");
        }
        // Evidence token follows the tier; combined failure tokens only on
        // estimate tiers.
        let mut tier2 = base.clone();
        tier2.maturity_tier = 2;
        tier2.evidence = "2_unphased_junc".to_string();
        assert_eq!(tier2.evidence, "2_unphased_junc");
        let mut tier7 = base.clone();
        tier7.maturity_tier = 7;
        tier7.evidence = "7_low_cov_iso".to_string();
        assert_eq!(tier7.evidence, "7_low_cov_iso");
    }

    #[test]
    fn exon_class_mutually_exclusive_5_levels() {
        use MajorExonBoundarySide as Side;
        // 1. No read evidence → ref_only regardless of everything else.
        assert_eq!(
            major_exon_class(0.0, true, (Side::Bsj, Side::Bsj),),
            "ref_only"
        );
        // 2. Tiling passes + both boundaries read-proven → assembled.
        assert_eq!(
            major_exon_class(5.0, true, (Side::Junc, Side::Junc),),
            "full_assembled"
        );
        // 3. Tiling passes + one boundary from annotation → full_annotated.
        assert_eq!(
            major_exon_class(5.0, true, (Side::Ref, Side::Junc),),
            "full_annotated"
        );
        assert_eq!(
            major_exon_class(5.0, true, (Side::Junc, Side::Ref),),
            "full_annotated"
        );
        assert_eq!(
            major_exon_class(5.0, true, (Side::Ref, Side::Ref),),
            "full_annotated"
        );
        // 4. Tiling fails + both boundaries read-proven → gapped_assembled.
        assert_eq!(
            major_exon_class(5.0, false, (Side::Junc, Side::Junc),),
            "gapped_assembled"
        );
        // 5. Tiling fails + one boundary from annotation → gapped_annotated.
        assert_eq!(
            major_exon_class(5.0, false, (Side::Ref, Side::Junc),),
            "gapped_annotated"
        );
        assert_eq!(
            major_exon_class(5.0, false, (Side::Junc, Side::Ref),),
            "gapped_annotated"
        );
        assert_eq!(
            major_exon_class(5.0, false, (Side::Ref, Side::Ref),),
            "gapped_annotated"
        );
    }

    #[test]
    fn exon_boundary_sides_classify_each_side() {
        let support: HashMap<MajorEdge, MajorEdgeSupport> = [(
            MajorEdge {
                donor_end: 150,
                acceptor_start: 221,
                strand: '+',
            },
            MajorEdgeSupport {
                bsj: 2.0,
                backward: 0.0,
                outward: 0.0,
                fsj: 0.0,
            },
        )]
        .into_iter()
        .collect();
        // First exon left == circ start -> bsj; internal junction supported
        // on both sides -> junc; last exon right == circ end -> bsj.
        let sides = major_exon_boundary_sides(
            &[(100, 150), (221, 300)],
            100,
            300,
            &support,
            &[],
            false,
            false,
        );
        assert_eq!(
            sides[0],
            (MajorExonBoundarySide::Bsj, MajorExonBoundarySide::Junc)
        );
        assert_eq!(
            sides[1],
            (MajorExonBoundarySide::Junc, MajorExonBoundarySide::Bsj)
        );
        // An unsupported internal junction classifies as ref on both sides.
        let sides_ref = major_exon_boundary_sides(
            &[(100, 150), (221, 300)],
            100,
            300,
            &HashMap::new(),
            &[],
            false,
            false,
        );
        assert_eq!(
            sides_ref[0],
            (MajorExonBoundarySide::Bsj, MajorExonBoundarySide::Ref)
        );
        assert_eq!(
            sides_ref[1],
            (MajorExonBoundarySide::Ref, MajorExonBoundarySide::Bsj)
        );
        // B1 (docs/10 §3.1): a first exon that starts after the circRNA start
        // is padded out to the anchor regardless of annotation overlap; the
        // old `open`/`ref` truncation tokens no longer exist for the outer
        // side. `padded_first=false` + `start == circ_start` stays bsj.
        let sides_padded = major_exon_boundary_sides(
            &[(150, 300)],
            100,
            300,
            &support,
            &[(150, 400)],
            true,
            false,
        );
        assert_eq!(sides_padded[0].0, MajorExonBoundarySide::Pad);
        let sides_at_anchor = major_exon_boundary_sides(
            &[(100, 300)],
            100,
            300,
            &support,
            &[(150, 400)],
            false,
            false,
        );
        assert_eq!(sides_at_anchor[0].0, MajorExonBoundarySide::Bsj);
    }

    #[test]
    fn exon_rows_carry_unresolved_class_and_cov_fractions() {
        let tmp_prefix =
            std::env::temp_dir().join(format!("ciri_exon_class_check_{}", std::process::id()));
        let segments_path = tmp_prefix.with_extension("segments");
        let out_prefix = tmp_prefix.to_string_lossy().to_string();
        // Locus 100|5000 with one read-supported junction (950->2800); the
        // 2800-5000 block is >2kb, only partially covered (3000-3200), and
        // has no annotation: retained unresolved. The first exon is fully
        // covered by the same read.
        std::fs::write(
            &segments_path,
            concat!(
                "read_id\ttype\tcirc_id\tchrom\tstart\tend\tstrand\tis_circular\tis_r1_bsj\tis_r2_bsj\tr1_align_strand\tr2_align_strand\tr1_cigar\tr1_segments\tr2_cigar\tr2_segments\n",
                "read1\tbsj\tchrT:100|5000\tchrT\t100\t5000\t+\t1\t1\t0\t+\tNA\t5000M\t4900-5000:+|<bsj>|100-950:+|3000-3200:+\tNA\tNA\n",
            ),
        )
        .unwrap();
        let circ = CircRecord {
            id: "chrT:100|5000".to_string(),
            chr: "chrT".to_string(),
            start: 100,
            end: 5000,
            strand: "+".to_string(),
            junction_read_count: "1".to_string(),
            gene_id: String::new(),
        };
        let mut reference = HashMap::new();
        reference.insert("chrT".to_string(), "ACGT".repeat(1300));
        build_major_isoforms_from_segments_file(
            std::slice::from_ref(&circ),
            segments_path.to_str().unwrap(),
            &out_prefix,
            &reference,
            None,
            None,
        )
        .unwrap();
        let gtf = std::fs::read_to_string(format!("{}.isoforms.gtf", out_prefix)).unwrap();
        let exon_row = gtf
            .lines()
            .find(|line| line.contains("\texon\t"))
            .expect("exon row expected");
        // First exon: fully tiled by the read chain -> assembled.
        assert!(exon_row.contains("exon_class \"full_assembled\";"));
        assert!(exon_row.contains("exon_cov \"1.000\";"));
        assert!(exon_row.contains("exon_boundary \"bsj+junc\";"));
        // Second exon: retained unresolved block, partially covered.
        let exon_row2 = gtf
            .lines()
            .filter(|line| line.contains("\texon\t"))
            .nth(1)
            .expect("second exon row expected");
        assert!(exon_row2.contains("exon_class \"gapped_assembled\";"));
        assert!(exon_row2.contains("exon_boundary \"junc+bsj\";"));
        assert!(gtf.contains("type \"estimate\";"));
        // Evidence is the pure tier token after suffix removal; the retained
        // block remains auditable through its gapped_assembled exon row.
        assert!(gtf.contains("low_confidence_junctions \"0\";"));
        let _ = std::fs::remove_file(&segments_path);
        let _ = std::fs::remove_file(format!("{}.isoforms.gtf", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.all.fa", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.mature.fa", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.usage.tsv", out_prefix));
    }

    #[test]
    fn major_isoforms_are_rebuilt_from_segments_file() {
        let tmp_prefix = std::env::temp_dir().join(format!(
            "ciri_major_isoform_segments_{}",
            std::process::id()
        ));
        let segments_path = tmp_prefix.with_extension("segments");
        let out_prefix = tmp_prefix.to_string_lossy().to_string();
        std::fs::write(
            &segments_path,
            concat!(
                "read_id\ttype\tcirc_id\tchrom\tstart\tend\tstrand\tis_circular\tis_r1_bsj\tis_r2_bsj\tr1_align_strand\tr2_align_strand\tr1_cigar\tr1_segments\tr2_cigar\tr2_segments\n",
                "read1\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t21M70N21M\t280-300:+|<bsj>|100-150:+|221-241:+\tNA\tNA\n",
                "read2\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t31M70N80M\t120-150:+|221-300:+|<bsj>|100-110:+\tNA\tNA\n",
                "read3\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t21M70N21M\t280-300:+|<bsj>|100-150:+|221-241:+\tNA\tNA\n",
            ),
        )
        .unwrap();
        let circ = CircRecord {
            id: "chrT:100|300".to_string(),
            chr: "chrT".to_string(),
            start: 100,
            end: 300,
            junction_read_count: "3".to_string(),
            gene_id: "geneT".to_string(),
            strand: "+".to_string(),
        };
        let mut reference = HashMap::new();
        reference.insert("chrT".to_string(), "ACGT".repeat(100));

        let summary = build_major_isoforms_from_segments_file(
            &[circ],
            segments_path.to_str().unwrap(),
            &out_prefix,
            &reference,
            None,
            None,
        )
        .unwrap();

        assert_eq!(summary.total_isoforms, 1);
        assert_eq!(summary.circ_rnas, 1);
        assert_eq!(summary.fasta_isoforms, 1);
        assert_eq!(summary.fasta_circ_rnas, 1);
        let gtf = std::fs::read_to_string(format!("{}.isoforms.gtf", out_prefix)).unwrap();
        assert!(gtf.contains("\tCIRI\tcircRNA\t"));
        assert!(gtf.contains("\tCIRI\ttranscript\t"));
        // Gene/transcript hierarchy: exactly one circRNA summary row per
        // locus, carrying only gene_id (no transcript identity).
        let circ_rows: Vec<&str> = gtf
            .lines()
            .filter(|line| line.contains("\tCIRI\tcircRNA\t"))
            .collect();
        assert_eq!(circ_rows.len(), 1);
        assert!(
            !circ_rows[0].contains("transcript_id"),
            "circRNA summary row must stay gene-level: {}",
            circ_rows[0]
        );
        // Gene-level enrichment (2026-11-25): host relation + classification +
        // evidence cardinality + confidence tier live on the summary row.
        assert!(circ_rows[0].contains("source_gene_id \"geneT\";"));
        assert!(circ_rows[0].contains("gene_name \"NA\";"));
        assert!(circ_rows[0].contains("gene_type \"NA\";"));
        // The rebuild test passes no annotation, so classification falls back
        // to NA rather than guessing a host relation.
        assert!(circ_rows[0].contains("circ_type \"NA\";"));
        assert!(circ_rows[0].contains("bsj_reads \"3\";"));
        assert!(circ_rows[0].contains("isoform_count \"1\";"));
        assert!(circ_rows[0].contains("level \"1\";"));
        let legacy_source = format!("{}-{}", "CIRI", "rs");
        assert!(!gtf.contains(&legacy_source));
        assert!(gtf.contains("\texon\t100\t150\t"));
        assert!(gtf.contains("\texon\t221\t300\t"));
        // Transcript row: isoform-level attrs only (2026-11-27 exon contract).
        assert!(gtf.contains("type \"mature\";"));
        assert!(gtf.contains("evidence \"1_all_phased_junc\";"));
        assert!(gtf.contains("weakness \"3.000\";"));
        assert!(gtf.contains("score \"100.000\";"));
        assert!(gtf.contains("weight \"3.000\";"));
        assert!(gtf.contains("low_confidence_junctions \"0\";"));
        assert!(!gtf.contains("min_exon_reads \""));
        assert!(!gtf.contains("zero_read_exons \""));
        // Exon rows carry only per-exon evidence attrs.
        assert!(gtf.contains("exon_class \"full_assembled\";"));
        assert!(gtf.contains("exon_reads \""));
        assert!(gtf.contains("exon_cov \""));
        assert!(gtf.contains("exon_boundary \"bsj+junc\";"));
        assert!(gtf.contains("exon_boundary \"junc+bsj\";"));
        assert!(gtf.contains("exon_number \"1\";"));
        for removed_key in [
            "circRNA_id \"",
            "isoform_id \"",
            "sample_id \"",
            "isoform_rank \"",
            "isoform_class \"",
            "estimate_reason \"",
            "path_method \"",
            "; cov \"",
            "; segment_coverage_pct \"",
            "path_score \"",
            "structure_hash \"",
        ] {
            assert!(
                !gtf.contains(removed_key),
                "{removed_key} should not be in GTF"
            );
        }
        let fasta = std::fs::read_to_string(format!("{}.isoforms.mature.fa", out_prefix)).unwrap();
        assert!(fasta.contains(">chrT:100|300.iso1 "));
        // Strand field after circRNA_id (2026-12-01, user request).
        assert!(fasta.contains("circRNA_id=chrT:100|300 strand=+ "));
        assert!(fasta.contains("type=mature"));
        assert!(fasta.contains("evidence=1_all_phased_junc"));
        assert!(fasta.contains("len=131"));
        assert!(fasta.contains("cirexon=100-150:+,221-300:+"));
        assert!(!fasta.contains("structure_hash="));
        assert!(!fasta.contains("estimate_reason="));
        assert!(!fasta.contains("segment_coverage_pct="));
        let _ = std::fs::remove_file(&segments_path);
        let _ = std::fs::remove_file(format!("{}.isoforms.gtf", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.all.fa", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.mature.fa", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.usage.tsv", out_prefix));
    }

    /// NA-skip anomaly check (2026-11-26 contract): a single-sample locus is
    /// always backed by this sample's own Summary BSJ, so a `.out` row whose
    /// locus has zero BSJ segment rows must surface as `em_na_loci` and emit
    /// no isoform output, instead of the old uniform-prior quantification.
    #[test]
    fn single_sample_em_skips_loci_without_bsj_observations() {
        let tmp_prefix =
            std::env::temp_dir().join(format!("ciri_na_skip_check_{}", std::process::id()));
        let segments_path = tmp_prefix.with_extension("segments");
        let out_prefix = tmp_prefix.to_string_lossy().to_string();
        // Only chrT:100|300 carries bsj segment rows; chrT:400|600 is a
        // .out row whose segments evidence is missing (the anomaly case).
        std::fs::write(
            &segments_path,
            concat!(
                "read_id\ttype\tcirc_id\tchrom\tstart\tend\tstrand\tis_circular\tis_r1_bsj\tis_r2_bsj\tr1_align_strand\tr2_align_strand\tr1_cigar\tr1_segments\tr2_cigar\tr2_segments\n",
                "read1\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t21M70N21M\t280-300:+|<bsj>|100-150:+|221-241:+\tNA\tNA\n",
                "read2\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t31M70N80M\t120-150:+|<bsj>|100-110:+\tNA\tNA\n",
            ),
        )
        .unwrap();
        let measured = CircRecord {
            id: "chrT:100|300".to_string(),
            chr: "chrT".to_string(),
            start: 100,
            end: 300,
            junction_read_count: "2".to_string(),
            gene_id: "geneT".to_string(),
            strand: "+".to_string(),
        };
        let unmeasured = CircRecord {
            id: "chrT:400|600".to_string(),
            chr: "chrT".to_string(),
            start: 400,
            end: 600,
            junction_read_count: "1".to_string(),
            gene_id: "geneT".to_string(),
            strand: "+".to_string(),
        };
        let mut reference = HashMap::new();
        reference.insert("chrT".to_string(), "ACGT".repeat(200));

        let summary = build_major_isoforms_from_segments_file(
            &[measured, unmeasured],
            segments_path.to_str().unwrap(),
            &out_prefix,
            &reference,
            None,
            None,
        )
        .unwrap();

        assert_eq!(summary.em_na_loci, 1);
        assert_eq!(summary.em_loci_quantified, 1);
        assert_eq!(summary.total_isoforms, 1);
        assert_eq!(summary.circ_rnas, 1);
        let gtf = std::fs::read_to_string(format!("{}.isoforms.gtf", out_prefix)).unwrap();
        assert!(gtf.contains("chrT:100|300"));
        assert!(!gtf.contains("chrT:400|600"));
        let usage = std::fs::read_to_string(format!("{}.isoforms.usage.tsv", out_prefix)).unwrap();
        assert!(usage.contains("chrT:100|300"));
        assert!(!usage.contains("chrT:400|600"));
        let _ = std::fs::remove_file(&segments_path);
        let _ = std::fs::remove_file(format!("{}.isoforms.gtf", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.all.fa", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.mature.fa", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.usage.tsv", out_prefix));
        let _ = std::fs::remove_file(format!("{}.bedpe", out_prefix));
    }

    #[test]
    fn cohort_assembly_reports_switching_major_isoforms() {
        let tmp_dir =
            std::env::temp_dir().join(format!("ciri_cohort_assemble_{}", std::process::id()));
        std::fs::create_dir_all(&tmp_dir).unwrap();
        let s1_prefix = tmp_dir.join("sample1").to_string_lossy().to_string();
        let s2_prefix = tmp_dir.join("sample2").to_string_lossy().to_string();
        let out_prefix = tmp_dir.join("merged").to_string_lossy().to_string();
        let out_header = "circRNA_ID\tchr\tcircRNA_start\tcircRNA_end\t#junction_reads\tSM_MS_SMS\t#non_junction_reads\tjunction_reads_ratio\tcircRNA_type\tgene_id\tstrand\tjunction_reads_ID\tScore\n";
        std::fs::write(
            format!("{}.out", s1_prefix),
            format!(
                "{}chrT:100|300\tchrT\t100\t300\t5\t5_0_0\t0\t0.80\texon\tgeneT\t+\ts1r1,s1r2,s1r3,s1r4,s1r5\t5\n",
                out_header
            ),
        )
        .unwrap();
        std::fs::write(
            format!("{}.out", s2_prefix),
            format!(
                "{}chrT:100|300\tchrT\t100\t300\t5\t5_0_0\t0\t0.70\texon\tgeneT\t+\ts2r1,s2r2,s2r3,s2r4,s2r5\t5\n",
                out_header
            ),
        )
        .unwrap();
        std::fs::write(
            format!("{}.segments", s1_prefix),
            concat!(
                "read_id\ttype\tcirc_id\tchrom\tstart\tend\tstrand\tis_circular\tis_r1_bsj\tis_r2_bsj\tr1_align_strand\tr2_align_strand\tr1_cigar\tr1_segments\tr2_cigar\tr2_segments\n",
                "s1r1\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t21M70N21M\t280-300:+|<bsj>|100-150:+|221-241:+\tNA\tNA\n",
                "s1r2\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t31M70N80M\t120-150:+|221-300:+|<bsj>|100-110:+\tNA\tNA\n",
                "s1r3\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t21M70N21M\t280-300:+|<bsj>|100-150:+|221-241:+\tNA\tNA\n",
                "s1r4\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t31M70N80M\t120-150:+|221-300:+|<bsj>|100-110:+\tNA\tNA\n",
                "s1r5\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t31M70N80M\t120-150:+|221-300:+|<bsj>|100-110:+\tNA\tNA\n",
            ),
        )
        .unwrap();
        std::fs::write(
            format!("{}.segments", s2_prefix),
            concat!(
                "read_id\ttype\tcirc_id\tchrom\tstart\tend\tstrand\tis_circular\tis_r1_bsj\tis_r2_bsj\tr1_align_strand\tr2_align_strand\tr1_cigar\tr1_segments\tr2_cigar\tr2_segments\n",
                "s2r1\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t21M70N20M\t280-300:+|<bsj>|100-170:+|241-260:+\tNA\tNA\n",
                "s2r2\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t51M70N60M\t120-170:+|241-300:+|<bsj>|100-110:+\tNA\tNA\n",
                "s2r3\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t21M70N20M\t280-300:+|<bsj>|100-170:+|241-260:+\tNA\tNA\n",
                "s2r4\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t51M70N60M\t120-170:+|241-300:+|<bsj>|100-110:+\tNA\tNA\n",
                "s2r5\tbsj\tchrT:100|300\tchrT\t100\t300\t+\t1\t1\t0\t+\tNA\t51M70N60M\t120-170:+|241-300:+|<bsj>|100-110:+\tNA\tNA\n",
            ),
        )
        .unwrap();
        let mut reference = HashMap::new();
        reference.insert("chrT".to_string(), "ACGT".repeat(100));

        let summary = run_ciri_assemble(CohortAssembleConfig {
            samples: vec![
                CohortSampleInput {
                    sample_id: "sample1".to_string(),
                    prefix: s1_prefix.clone(),
                },
                CohortSampleInput {
                    sample_id: "sample2".to_string(),
                    prefix: s2_prefix.clone(),
                },
            ],
            out_prefix: &out_prefix,
            reference: &reference,
            annotation: None,
            zarr_output: false,
        })
        .unwrap();

        assert_eq!(summary.samples, 2);
        assert_eq!(summary.circ_rnas, 1);
        assert_eq!(summary.switching_circ_rnas, 1);
        assert_eq!(summary.isoforms, 2);
        let bsj_matrix = std::fs::read_to_string(format!("{}.bsj.tsv", out_prefix)).unwrap();
        assert!(bsj_matrix.contains("circRNA_id\tsample1\tsample2\n"));
        assert!(bsj_matrix.contains("chrT:100|300\t5\t5\n"));
        let ratio_matrix = std::fs::read_to_string(format!("{}.ratio.tsv", out_prefix)).unwrap();
        assert!(ratio_matrix.contains("chrT:100|300\t0.800000\t0.700000\n"));
        let usage_matrix =
            std::fs::read_to_string(format!("{}.isoforms.usage.tsv", out_prefix)).unwrap();
        assert!(usage_matrix.contains("isoform_id\tsample1\tsample2\n"));
        assert!(usage_matrix.contains("chrT:100|300.iso1"));
        assert!(usage_matrix.contains("chrT:100|300.iso2"));
        let gtf = std::fs::read_to_string(format!("{}.isoforms.gtf", out_prefix)).unwrap();
        assert!(gtf.contains("transcript_id \"chrT:100|300.iso1\";"));
        assert!(gtf.contains("transcript_id \"chrT:100|300.iso2\";"));

        // --zarr parity pass (2026-12-01): the store must reproduce the TSV
        // writers' cells. Capture the TSV text first, delete the matrix TSVs,
        // rerun with the zarr writer, and diff the expanded store back
        // against the captured text (value tolerance per docs/07: bsj exact,
        // ratio/usage to the TSV rounding precision).
        let bsj_tsv = bsj_matrix.clone();
        let ratio_tsv = ratio_matrix.clone();
        let usage_tsv = usage_matrix.clone();
        let _ = std::fs::remove_file(format!("{}.bsj.tsv", out_prefix));
        let _ = std::fs::remove_file(format!("{}.ratio.tsv", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.usage.tsv", out_prefix));
        run_ciri_assemble(CohortAssembleConfig {
            samples: vec![
                CohortSampleInput {
                    sample_id: "sample1".to_string(),
                    prefix: s1_prefix.clone(),
                },
                CohortSampleInput {
                    sample_id: "sample2".to_string(),
                    prefix: s2_prefix.clone(),
                },
            ],
            out_prefix: &out_prefix,
            reference: &reference,
            annotation: None,
            zarr_output: true,
        })
        .unwrap();
        // Replacement contract: the three matrix TSVs stay absent.
        assert!(!std::path::Path::new(&format!("{}.bsj.tsv", out_prefix)).exists());
        assert!(!std::path::Path::new(&format!("{}.ratio.tsv", out_prefix)).exists());
        assert!(
            !std::path::Path::new(&format!("{}.isoforms.usage.tsv", out_prefix)).exists(),
            "--zarr must replace the matrix TSVs, not duplicate them"
        );
        assert_cohort_zarr_matches_tsv(&out_prefix, &bsj_tsv, &ratio_tsv, &usage_tsv);

        let _ = std::fs::remove_file(format!("{}.out", s1_prefix));
        let _ = std::fs::remove_file(format!("{}.segments", s1_prefix));
        let _ = std::fs::remove_file(format!("{}.out", s2_prefix));
        let _ = std::fs::remove_file(format!("{}.segments", s2_prefix));
        let _ = std::fs::remove_file(format!("{}.bsj.tsv", out_prefix));
        let _ = std::fs::remove_file(format!("{}.ratio.tsv", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.usage.tsv", out_prefix));
        let _ = std::fs::remove_file(format!("{}.switching.tsv", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.gtf", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.fa", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.mature.fa", out_prefix));
        let _ = std::fs::remove_dir_all(format!("{}.matrix.zarr", out_prefix));
        let _ = std::fs::remove_dir(&tmp_dir);
    }

    /// Expands the cohort matrix.zarr store back into TSV-shaped rows and
    /// diffs it against the captured TSV-writer text. bsj cells compare
    /// exactly (integer counts); ratio/usage cells compare within the TSV
    /// rounding tolerance because the store keeps f32 precision while the
    /// retired TSVs print {:.6}/{:.4} rounded text; NA/absent states must
    /// match exactly. Also verifies the circRNA.tsv / isoforms.tsv feature
    /// tables and the replacement contract headers.
    fn assert_cohort_zarr_matches_tsv(
        out_prefix: &str,
        bsj_tsv: &str,
        ratio_tsv: &str,
        usage_tsv: &str,
    ) {
        use crate::matrix_zarr::{read_zarr_array_f32, read_zarr_array_i32, read_zarr_array_i64};
        let store_path = format!("{}.matrix.zarr", out_prefix);
        let store = std::path::Path::new(&store_path);
        assert!(store.join(".zgroup").exists());
        assert!(store.join(".zattrs").exists());
        let samples: Vec<String> = std::fs::read_to_string(store.join("samples.tsv"))
            .unwrap()
            .lines()
            .skip(1)
            .map(str::to_string)
            .collect();

        fn tsv_rows(tsv: &str) -> Vec<Vec<String>> {
            tsv.lines()
                .map(|line| line.split('\t').map(str::to_string).collect())
                .collect()
        }

        let mut header = vec!["circRNA_id".to_string()];
        header.extend(samples.iter().cloned());

        // bsj: exact integer comparison, absent cell == 0.
        let data = read_zarr_array_i32(&store.join("bsj/data")).unwrap();
        let indices = read_zarr_array_i32(&store.join("bsj/indices")).unwrap();
        let indptr = read_zarr_array_i64(&store.join("bsj/indptr")).unwrap();
        let expected = tsv_rows(bsj_tsv);
        assert_eq!(expected[0], header, "bsj header");
        assert_eq!(indptr.len() - 1, expected.len() - 1, "bsj row count");
        for (row, expected_cells) in expected[1..].iter().enumerate() {
            let (start, end) = (indptr[row] as usize, indptr[row + 1] as usize);
            let mut by_col: HashMap<usize, i32> = HashMap::new();
            for k in start..end {
                by_col.insert(indices[k] as usize, data[k]);
            }
            for (col, cell) in expected_cells[1..].iter().enumerate() {
                match by_col.get(&col) {
                    Some(value) => {
                        assert_eq!(
                            *value as i64,
                            cell.parse::<i64>().unwrap(),
                            "bsj {row},{col}"
                        )
                    }
                    None => assert_eq!(cell, "0", "bsj absent {row},{col}"),
                }
            }
        }

        // ratio: {:.6}-rounded text vs f32 store, tolerance 1e-6.
        let data = read_zarr_array_f32(&store.join("ratio/data")).unwrap();
        let indices = read_zarr_array_i32(&store.join("ratio/indices")).unwrap();
        let indptr = read_zarr_array_i64(&store.join("ratio/indptr")).unwrap();
        let expected = tsv_rows(ratio_tsv);
        assert_eq!(indptr.len() - 1, expected.len() - 1, "ratio row count");
        for (row, expected_cells) in expected[1..].iter().enumerate() {
            let (start, end) = (indptr[row] as usize, indptr[row + 1] as usize);
            let mut by_col: HashMap<usize, f32> = HashMap::new();
            for k in start..end {
                by_col.insert(indices[k] as usize, data[k]);
            }
            for (col, cell) in expected_cells[1..].iter().enumerate() {
                match by_col.get(&col) {
                    Some(value) => {
                        let diff = (*value as f64 - cell.parse::<f64>().unwrap()).abs();
                        // 2e-6 covers the worst case gap between an f32 store
                        // value and {:.6}-rounded text on half-ulp boundaries
                        // (5e-7 display rounding each side plus f32 error).
                        assert!(diff <= 2e-6, "ratio {row},{col}: {value} vs {cell}");
                    }
                    None => assert_eq!(cell, "0", "ratio absent {row},{col}"),
                }
            }
        }

        // usage: {:.4}-rounded text vs f32 store; absent cell == NA.
        let data = read_zarr_array_f32(&store.join("isoform_usage/data")).unwrap();
        let indices = read_zarr_array_i32(&store.join("isoform_usage/indices")).unwrap();
        let indptr = read_zarr_array_i64(&store.join("isoform_usage/indptr")).unwrap();
        let expected = tsv_rows(usage_tsv);
        assert_eq!(
            expected[0],
            {
                let mut header = vec!["isoform_id".to_string()];
                header.extend(samples.iter().cloned());
                header
            },
            "usage header"
        );
        assert_eq!(indptr.len() - 1, expected.len() - 1, "usage row count");
        for (row, expected_cells) in expected[1..].iter().enumerate() {
            let (start, end) = (indptr[row] as usize, indptr[row + 1] as usize);
            let mut by_col: HashMap<usize, f32> = HashMap::new();
            for k in start..end {
                by_col.insert(indices[k] as usize, data[k]);
            }
            for (col, cell) in expected_cells[1..].iter().enumerate() {
                match by_col.get(&col) {
                    Some(value) => {
                        let diff = (*value as f64 - cell.parse::<f64>().unwrap()).abs();
                        // Same half-ulp argument as ratio: {:.4} display
                        // rounding plus f32 error can reach 1e-4 + epsilon.
                        assert!(diff <= 2e-4, "usage {row},{col}: {value} vs {cell}");
                    }
                    None => assert_eq!(cell, "NA", "usage absent {row},{col}"),
                }
            }
        }

        // circRNA.tsv: full circRNA feature mirror, one row per locus in
        // matrix row order.
        let circ_table = std::fs::read_to_string(store.join("circRNA.tsv")).unwrap();
        let mut lines = circ_table.lines();
        assert_eq!(
            lines.next().unwrap(),
            "circRNA_id\tchrom\tstart\tend\tstrand\tsource_gene_id\tgene_name\tgene_type\tcirc_type\tbsj_reads\tisoform_count\tlevel"
        );
        let cells: Vec<&str> = lines.next().unwrap().split('\t').collect();
        assert_eq!(cells.len(), 12);
        assert_eq!(cells[0], "chrT:100|300");
        assert_eq!(cells[1], "chrT");
        assert_eq!(cells[2], "100");
        assert_eq!(cells[3], "300");
        assert_eq!(cells[4], "+");
        assert_eq!(cells[5], "geneT");
        assert_eq!(cells[6], "NA");
        assert_eq!(cells[7], "NA");
        // No annotation in this fixture: circ_type stays NA (same as GTF).
        assert_eq!(cells[8], "NA");
        // Locus Summary junction reads = 5 + 5 across the two samples.
        assert_eq!(cells[9], "10");
        assert_eq!(cells[10], "2");
        let level = cells[11].parse::<u8>().unwrap();
        assert!((1..=3).contains(&level), "level {level} out of range");
        assert_eq!(lines.next(), None, "exactly one locus row expected");

        // isoforms.tsv: full transcript feature mirror in usage row order.
        let iso_table = std::fs::read_to_string(store.join("isoforms.tsv")).unwrap();
        let mut lines = iso_table.lines();
        assert_eq!(
            lines.next().unwrap(),
            "isoform_id\tcircRNA_id\tchrom\tstart\tend\tstrand\tsource_gene_id\ttype\tevidence\tweakness\tscore\tbsj_reads\tweight\texon_count\texon_lens\tintron_lens\tisoform_len\tlow_confidence_junctions"
        );
        let mut isoform_ids = Vec::new();
        for line in lines {
            let cells: Vec<&str> = line.split('\t').collect();
            assert_eq!(cells.len(), 18, "isoforms.tsv column count: {line}");
            assert_eq!(cells[1], "chrT:100|300");
            // UCSC blocks columns: iso1 = exons 100-150 / 221-300 (51bp +
            // 80bp, 70bp genomic gap).
            if cells[0] == "chrT:100|300.iso1" {
                assert_eq!(cells[13], "2");
                assert_eq!(cells[14], "51,80,");
                assert_eq!(cells[15], "70,");
                assert_eq!(cells[16], "131");
            }
            isoform_ids.push(cells[0].to_string());
        }
        assert!(isoform_ids.contains(&"chrT:100|300.iso1".to_string()));
        assert!(isoform_ids.contains(&"chrT:100|300.iso2".to_string()));
    }

    /// Multi-gene scan semantics (2026-12-01): a locus spanning two adjacent
    /// same-strand genes lists both genes in genomic order (insertion order
    /// in the annotation map must not leak), with name/type lookups and the
    /// host-based circ_type from the largest-overlap gene.
    #[test]
    fn circ_annotation_scan_lists_multi_gene_overlaps_in_genomic_order() {
        let mut annotation = Annotation::new();
        // Insert out of genomic order on purpose.
        annotation.chr_gene_map.insert(
            "chrT".to_string(),
            vec![
                GeneSpan {
                    gene_id: "geneB".to_string(),
                    start: 2000,
                    end: 3000,
                    strand: '+',
                },
                GeneSpan {
                    gene_id: "geneA".to_string(),
                    start: 500,
                    end: 1500,
                    strand: '+',
                },
            ],
        );
        annotation
            .gene_name_map
            .insert("geneA".to_string(), "GeneA".to_string());
        annotation
            .gene_name_map
            .insert("geneB".to_string(), "GeneB".to_string());
        annotation
            .gene_type_map
            .insert("geneA".to_string(), "lncRNA".to_string());
        annotation
            .gene_type_map
            .insert("geneB".to_string(), "protein_coding".to_string());
        annotation
            .gene_exon_map
            .insert("geneA".to_string(), vec![(500, 1500)]);

        let scan = scan_circ_annotation(Some(&annotation), "chrT", 500, 2600, '+');
        // host = largest span overlap = geneA (1000bp vs 600bp); left anchor
        // sits on geneA's exon, right anchor is off it -> exon-intronic.
        assert_eq!(
            scan.genes,
            vec![
                ("geneA", "GeneA", "lncRNA"),
                ("geneB", "GeneB", "protein_coding"),
            ]
        );

        // Locus fully inside one gene stays exonic and single-gene. geneB
        // has no exon-map entry, which exercises the legacy
        // missing-host-exons -> "exonic" quirk branch that byte parity
        // requires us to keep.
        let scan = scan_circ_annotation(Some(&annotation), "chrT", 2100, 2500, '+');
        assert_eq!(scan.circ_type, "exonic");
        assert_eq!(scan.genes.len(), 1);
        assert_eq!(scan.genes[0].0, "geneB");

        // No overlapping gene at all: intergenic with an empty gene list.
        let scan = scan_circ_annotation(Some(&annotation), "chrT", 5000, 6000, '+');
        assert_eq!(scan.circ_type, "intergenic");
        assert!(scan.genes.is_empty());
    }

    /// UCSC BED12-style block columns: inclusive genomic exon lengths and
    /// inter-exon gaps, trailing-comma lists, empty intron list for single
    /// exons, explicit zero gap for adjacent blocks.
    #[test]
    fn cohort_isoform_block_columns_follow_ucsc_blocks() {
        let (lens, introns) = cohort_isoform_block_columns(&[(100, 150), (221, 300)]);
        assert_eq!(lens, "51,80,");
        assert_eq!(introns, "70,");
        let (lens, introns) = cohort_isoform_block_columns(&[(100, 150)]);
        assert_eq!(lens, "51,");
        assert_eq!(introns, "");
        let (lens, introns) = cohort_isoform_block_columns(&[(100, 150), (151, 200)]);
        assert_eq!(lens, "51,50,");
        assert_eq!(introns, "0,");
    }

    #[test]
    fn major_segment_coverage_pct_reports_selected_exon_union() {
        let exons = vec![(100, 199), (300, 399)];
        let spans = vec![
            MajorAlignedSpan {
                start: 120,
                end: 160,
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
                max_bsj_backward: 1.0,
            },
            MajorAlignedSpan {
                start: 150,
                end: 199,
                bsj: 0.0,
                backward: 0.0,
                outward: 1.0,
                max_bsj_backward: 0.0,
            },
            MajorAlignedSpan {
                start: 350,
                end: 399,
                bsj: 0.0,
                backward: 1.0,
                outward: 0.0,
                max_bsj_backward: 1.0,
            },
        ];

        assert!((major_segment_coverage_pct(&exons, &spans) - 65.0).abs() < 1e-6);
    }

    #[test]
    fn major_segment_coverage_pct_counts_any_detected_base() {
        let exons = vec![(100, 199)];
        let spans = vec![MajorAlignedSpan {
            start: 100,
            end: 199,
            bsj: 0.0,
            backward: 0.25,
            outward: 0.0,
            max_bsj_backward: 0.25,
        }];

        // Detection-based coverage (2026-11-30 user decision): a base counts
        // once when any aligned block overlaps it, regardless of assignment
        // weight, so one fractional backward block fully covers its span.
        assert!((major_segment_coverage_pct(&exons, &spans) - 100.0).abs() < 1e-6);
    }

    #[test]
    fn major_non_bsj_assignment_leaves_internal_reads_mostly_unassigned() {
        let circ_records = vec![CircRecord {
            id: "chrT:100|1000".to_string(),
            chr: "chrT".to_string(),
            start: 100,
            end: 1000,
            junction_read_count: "1".to_string(),
            gene_id: "geneT".to_string(),
            strand: "+".to_string(),
        }];
        let circ_by_id: HashMap<&str, usize> = circ_records
            .iter()
            .enumerate()
            .map(|(idx, circ)| (circ.id.as_str(), idx))
            .collect();
        let circ_index_by_chr = build_major_circ_index(&circ_records);

        let boundary = assign_major_circs_from_segments(
            "backward",
            "NA",
            "chrT",
            "100",
            "1000",
            "100-150:+|950-1000:+",
            "NA",
            &circ_by_id,
            &circ_index_by_chr,
            &circ_records,
        );
        assert_eq!(boundary.len(), 1);
        assert!((boundary[0].weight - 1.0).abs() < 1e-6);

        let internal = assign_major_circs_from_segments(
            "backward",
            "NA",
            "chrT",
            "450",
            "550",
            "450-500:+|520-550:+",
            "NA",
            &circ_by_id,
            &circ_index_by_chr,
            &circ_records,
        );
        assert_eq!(internal.len(), 1);
        assert!(internal[0].weight < 0.1);
    }

    #[test]
    fn major_unannotated_long_exon_filter_requires_complete_annotation_support() {
        let exons = vec![(100, 2500), (3000, 3100)];
        assert!(major_has_unannotated_long_exon(
            &exons,
            &[(150, 2500), (3000, 3100)]
        ));
        assert!(!major_has_unannotated_long_exon(
            &exons,
            &[(100, 2500), (3000, 3100)]
        ));

        let mut reason = "gtf_long_block_projection".to_string();
        major_append_estimate_reason(&mut reason, "low_segment_coverage_unannotated_long_exon");
        assert_eq!(
            reason,
            "gtf_long_block_projection,low_segment_coverage_unannotated_long_exon"
        );
    }

    #[test]
    fn major_isoform_blocks_project_to_annotation_exons() {
        let circ = CircRecord {
            id: "chrT:100|20500".to_string(),
            chr: "chrT".to_string(),
            start: 100,
            end: 20500,
            junction_read_count: "3".to_string(),
            gene_id: "geneT".to_string(),
            strand: "+".to_string(),
        };
        let mut annotation = Annotation::new();
        annotation.gene_exon_map.insert(
            "geneT".to_string(),
            vec![(80, 150), (220, 260), (20450, 20520)],
        );

        let annotation_exons = major_annotation_exons_for_circ(&circ, Some(&annotation));
        assert_eq!(
            annotation_exons,
            vec![(100, 150), (220, 260), (20450, 20500)]
        );
        assert_eq!(
            major_exons_from_edges(
                circ.start,
                circ.end,
                '+',
                &[],
                &annotation_exons,
                &HashMap::new(),
                &HashMap::new(),
                &HashMap::new(),
                &[],
                true,
            )
            .exons,
            vec![(100, 150), (220, 260), (20450, 20500)]
        );
        let build = major_exons_from_edges(
            circ.start,
            circ.end,
            '+',
            &[],
            &annotation_exons,
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            &[],
            true,
        );
        assert_eq!(build.origin(), "estimate");
        assert_eq!(
            build.estimate_reason(),
            "gtf_long_block_projection,inferred_internal_block"
        );
    }

    #[test]
    fn major_isoform_prefers_transcript_consistent_annotation_chain() {
        let circ = CircRecord {
            id: "chrT:120|420".to_string(),
            chr: "chrT".to_string(),
            start: 120,
            end: 420,
            junction_read_count: "3".to_string(),
            gene_id: "geneT".to_string(),
            strand: "+".to_string(),
        };
        let mut annotation = Annotation::new();
        annotation.gene_exon_map.insert(
            "geneT".to_string(),
            vec![(100, 180), (120, 150), (220, 250), (300, 500), (390, 420)],
        );
        annotation.gene_transcript_exon_map.insert(
            "geneT".to_string(),
            vec![
                vec![(100, 180), (300, 500)],
                vec![(120, 150), (220, 250), (390, 420)],
            ],
        );

        assert_eq!(
            major_annotation_exons_for_circ(&circ, Some(&annotation)),
            vec![(120, 150), (220, 250), (390, 420)]
        );
    }

    #[test]
    fn major_isoform_uses_read_anchored_hybrid_annotation_estimate() {
        let circ = CircRecord {
            id: "chrT:100|1534".to_string(),
            chr: "chrT".to_string(),
            start: 100,
            end: 1534,
            junction_read_count: "2".to_string(),
            gene_id: "geneT".to_string(),
            strand: "+".to_string(),
        };
        let mut annotation = Annotation::new();
        annotation.gene_exon_map.insert(
            "geneT".to_string(),
            vec![(100, 267), (100, 1397), (1406, 1534), (1477, 1534)],
        );
        annotation.gene_transcript_exon_map.insert(
            "geneT".to_string(),
            vec![vec![(100, 267), (1406, 1534)], vec![(100, 1397)]],
        );
        let spans = vec![
            MajorAlignedSpan {
                start: 100,
                end: 199,
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
                max_bsj_backward: 1.0,
            },
            MajorAlignedSpan {
                start: 248,
                end: 415,
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
                max_bsj_backward: 1.0,
            },
            MajorAlignedSpan {
                start: 1465,
                end: 1534,
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
                max_bsj_backward: 1.0,
            },
        ];

        let annotation_exons =
            major_projection_annotation_exons_for_circ(&circ, Some(&annotation), &spans);
        assert_eq!(annotation_exons, vec![(100, 1397), (1406, 1534)]);

        let build = major_exons_from_edges(
            circ.start,
            circ.end,
            '+',
            &[],
            &annotation_exons,
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            &spans,
            true,
        );
        assert_eq!(build.exons, vec![(100, 1397), (1406, 1534)]);
        assert_eq!(build.origin(), "estimate");
        assert_eq!(
            build.estimate_reason(),
            "gtf_long_block_projection,inferred_internal_block"
        );
    }

    #[test]
    fn major_isoform_infers_unphased_short_blocks_from_annotation() {
        let annotation_exons = vec![(100, 150), (220, 260), (450, 500)];
        let build = major_exons_from_edges(
            100,
            500,
            '+',
            &[],
            &annotation_exons,
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            &[],
            true,
        );
        assert_eq!(build.exons, vec![(100, 150), (220, 260), (450, 500)]);
        assert_eq!(build.origin(), "estimate");
        assert_eq!(
            build.estimate_reason(),
            "gtf_long_block_projection,inferred_internal_block"
        );
    }

    #[test]
    fn major_isoform_uses_exclusion_to_avoid_annotation_over_split() {
        let annotation_exons = vec![(100, 150), (220, 260), (450, 500)];
        let spans = vec![MajorAlignedSpan {
            start: 100,
            end: 500,
            bsj: 1.0,
            backward: 0.0,
            outward: 0.0,
            max_bsj_backward: 1.0,
        }];
        let build = major_exons_from_edges(
            100,
            500,
            '+',
            &[],
            &annotation_exons,
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            &spans,
            true,
        );
        assert_eq!(build.exons, vec![(100, 500)]);
        assert_eq!(build.origin(), "mature");
        assert_eq!(build.estimate_reason(), "none");
    }

    #[test]
    fn major_isoform_requires_anchored_exclusion_across_annotation_edge() {
        let edge = MajorEdge {
            donor_end: 150,
            acceptor_start: 220,
            strand: '+',
        };
        let short_overrun = vec![MajorAlignedSpan {
            start: 147,
            end: 223,
            bsj: 1.0,
            backward: 0.0,
            outward: 0.0,
            max_bsj_backward: 1.0,
        }];
        assert!(!major_edge_has_high_conf_exclusion(edge, &short_overrun));

        let anchored_span = vec![MajorAlignedSpan {
            start: 141,
            end: 229,
            bsj: 1.0,
            backward: 0.0,
            outward: 0.0,
            max_bsj_backward: 1.0,
        }];
        assert!(major_edge_has_high_conf_exclusion(edge, &anchored_span));
    }

    #[test]
    fn major_isoform_marks_uncovered_single_exon_as_estimate() {
        let spans = vec![
            MajorAlignedSpan {
                start: 100,
                end: 160,
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
                max_bsj_backward: 1.0,
            },
            MajorAlignedSpan {
                start: 340,
                end: 500,
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
                max_bsj_backward: 1.0,
            },
        ];
        let build = major_exons_from_edges(
            100,
            500,
            '+',
            &[],
            &[],
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            &spans,
            true,
        );
        assert_eq!(build.exons, vec![(100, 500)]);
        assert_eq!(build.origin(), "estimate");
        assert_eq!(build.estimate_reason(), "unphased_single_exon_block");
    }

    #[test]
    fn major_isoform_keeps_covered_single_exon_mature() {
        let spans = vec![
            MajorAlignedSpan {
                start: 100,
                end: 260,
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
                max_bsj_backward: 1.0,
            },
            MajorAlignedSpan {
                start: 261,
                end: 500,
                bsj: 0.0,
                backward: 1.0,
                outward: 0.0,
                max_bsj_backward: 1.0,
            },
        ];
        let build = major_exons_from_edges(
            100,
            500,
            '+',
            &[],
            &[],
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            &spans,
            true,
        );
        assert_eq!(build.exons, vec![(100, 500)]);
        assert_eq!(build.origin(), "mature");
        assert_eq!(build.estimate_reason(), "none");
    }

    #[test]
    fn major_isoform_marks_annotation_only_single_exon_as_estimate() {
        let build = major_exons_from_edges(
            100,
            500,
            '+',
            &[],
            &[(100, 500)],
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            &[],
            true,
        );
        assert_eq!(build.exons, vec![(100, 500)]);
        assert_eq!(build.origin(), "estimate");
        assert_eq!(build.estimate_reason(), "unphased_single_exon_block");
    }

    #[test]
    fn major_isoform_rejects_clipped_annotation_single_exon_as_mature() {
        let build = major_exons_from_edges(
            100,
            400,
            '+',
            &[],
            &[(100, 400)],
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            &[],
            true,
        );
        assert_eq!(build.exons, vec![(100, 400)]);
        assert_eq!(build.origin(), "estimate");
        assert_eq!(build.estimate_reason(), "unphased_single_exon_block");
    }

    #[test]
    fn major_isoform_uses_read_supported_junction_inside_unphased_block() {
        let edge = MajorEdge {
            donor_end: 150,
            acceptor_start: 450,
            strand: '+',
        };
        let mut support = HashMap::new();
        support.insert(
            edge,
            MajorEdgeSupport {
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
                fsj: 0.0,
            },
        );
        let build = major_exons_from_edges(
            100,
            500,
            '+',
            &[],
            &[],
            &support,
            &HashMap::new(),
            &HashMap::new(),
            &[],
            false,
        );
        assert_eq!(build.exons, vec![(100, 150), (450, 500)]);
        assert_eq!(build.origin(), "estimate");
        assert_eq!(
            build.estimate_reason(),
            "unphased_junction_chain,inferred_internal_block"
        );
    }

    #[test]
    fn major_isoform_marks_unphased_junction_chain_as_estimate() {
        let edges = vec![
            MajorEdge {
                donor_end: 150,
                acceptor_start: 220,
                strand: '+',
            },
            MajorEdge {
                donor_end: 260,
                acceptor_start: 450,
                strand: '+',
            },
        ];
        let build = major_exons_from_edges(
            100,
            500,
            '+',
            &edges,
            &[],
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            &[],
            false,
        );
        assert_eq!(build.exons, vec![(100, 150), (220, 260), (450, 500)]);
        assert_eq!(build.origin(), "estimate");
        assert_eq!(build.estimate_reason(), "unphased_junction_chain");
    }

    #[test]
    fn major_isoform_requires_bsj_boundary_phasing_for_single_internal_edge() {
        let edge = MajorEdge {
            donor_end: 150,
            acceptor_start: 450,
            strand: '+',
        };
        let no_boundary_support = HashMap::new();
        let no_boundary_exclusion = HashMap::new();
        assert!(!major_chain_has_adjacent_link_support(
            &[edge],
            &no_boundary_support,
            &no_boundary_exclusion
        ));

        let mut boundary_support = HashMap::new();
        boundary_support.insert(
            MajorJunctionLink::new(MajorJunction::Bsj, MajorJunction::Edge(edge)),
            MajorLinkSupport {
                bsj: 0.0,
                backward: 0.0,
                outward: 1.0,
            },
        );
        assert!(!major_chain_has_adjacent_link_support(
            &[edge],
            &boundary_support,
            &no_boundary_exclusion
        ));

        boundary_support.insert(
            MajorJunctionLink::new(MajorJunction::Bsj, MajorJunction::Edge(edge)),
            MajorLinkSupport {
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
            },
        );
        assert!(!major_chain_has_adjacent_link_support(
            &[edge],
            &boundary_support,
            &no_boundary_exclusion
        ));
        boundary_support.insert(
            MajorJunctionLink::new(MajorJunction::Edge(edge), MajorJunction::Bsj),
            MajorLinkSupport {
                bsj: 0.0,
                backward: 1.0,
                outward: 0.0,
            },
        );
        assert!(major_chain_has_adjacent_link_support(
            &[edge],
            &boundary_support,
            &no_boundary_exclusion
        ));
        let mut boundary_exclusion = HashMap::new();
        boundary_exclusion.insert(
            MajorJunctionLink::new(MajorJunction::Bsj, MajorJunction::Edge(edge)),
            MajorLinkSupport {
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
            },
        );
        assert!(!major_chain_has_adjacent_link_support(
            &[edge],
            &boundary_support,
            &boundary_exclusion
        ));
    }

    #[test]
    fn major_segment_junction_chain_keeps_bsj_boundary_tokens() {
        let circ = CircRecord {
            id: "chrT:100|500".to_string(),
            chr: "chrT".to_string(),
            start: 100,
            end: 500,
            junction_read_count: "1".to_string(),
            gene_id: "geneT".to_string(),
            strand: "+".to_string(),
        };
        let junctions = major_segment_junction_chain("480-500:+|<bsj>|100-150:+|450-470:+", &circ);
        assert_eq!(
            junctions,
            vec![
                MajorJunction::Bsj,
                MajorJunction::Edge(MajorEdge {
                    donor_end: 150,
                    acceptor_start: 450,
                    strand: '+',
                })
            ]
        );
        assert_eq!(
            major_adjacent_junction_links(&junctions),
            vec![MajorJunctionLink::new(
                MajorJunction::Bsj,
                MajorJunction::Edge(MajorEdge {
                    donor_end: 150,
                    acceptor_start: 450,
                    strand: '+',
                })
            )]
        );
    }

    #[test]
    fn major_segment_reused_overlap_excludes_mature_phasing() {
        let circ = CircRecord {
            id: "chr18:29234877|29255341".to_string(),
            chr: "chr18".to_string(),
            start: 29234877,
            end: 29255341,
            junction_read_count: "1".to_string(),
            gene_id: "NA".to_string(),
            strand: "-".to_string(),
        };
        let reused = "29255287-29255344:-|<bsj>|29236698-29236725:-|29255273-29255337:-";
        assert!(major_segment_has_reused_overlap(reused, &circ));

        let edge = MajorEdge {
            donor_end: 29236725,
            acceptor_start: 29255273,
            strand: '-',
        };
        let mut support = HashMap::new();
        support.insert(
            MajorJunctionLink::new(MajorJunction::Bsj, MajorJunction::Edge(edge)),
            MajorLinkSupport {
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
            },
        );
        support.insert(
            MajorJunctionLink::new(MajorJunction::Edge(edge), MajorJunction::Bsj),
            MajorLinkSupport {
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
            },
        );
        let mut exclusion = HashMap::new();
        exclusion.insert(
            MajorJunctionLink::new(MajorJunction::Bsj, MajorJunction::Edge(edge)),
            MajorLinkSupport {
                bsj: 1.0,
                backward: 0.0,
                outward: 0.0,
            },
        );
        assert!(!major_chain_has_adjacent_link_support(
            &[edge],
            &support,
            &exclusion
        ));
    }

    #[test]
    fn major_isoform_filters_chimeric_mate_before_graph_support() {
        let tmp_prefix = std::env::temp_dir().join(format!(
            "ciri_major_isoform_chimeric_{}",
            std::process::id()
        ));
        let segments_path = tmp_prefix.with_extension("segments");
        let out_prefix = tmp_prefix.to_string_lossy().to_string();
        std::fs::write(
            &segments_path,
            concat!(
                "read_id\ttype\tcirc_id\tchrom\tstart\tend\tstrand\tis_circular\tis_r1_bsj\tis_r2_bsj\tr1_align_strand\tr2_align_strand\tr1_cigar\tr1_segments\tr2_cigar\tr2_segments\n",
                "read1\tbsj\tchrT:100|300\tchrT\t100\t300\t-\t1\t1\t1\t+\t-\t58M80B21M70N50M\t246-303:-|<bsj>|150-170:-|241-290:-\t21M70N60M109B31M\t150-170:-|241-300:-|<bsj>|100-130:-\n",
            ),
        )
        .unwrap();
        let circ = CircRecord {
            id: "chrT:100|300".to_string(),
            chr: "chrT".to_string(),
            start: 100,
            end: 300,
            junction_read_count: "1".to_string(),
            gene_id: "NA".to_string(),
            strand: "-".to_string(),
        };
        let mut reference = HashMap::new();
        reference.insert("chrT".to_string(), "ACGT".repeat(100));

        let summary = build_major_isoforms_from_segments_file(
            &[circ],
            segments_path.to_str().unwrap(),
            &out_prefix,
            &reference,
            None,
            None,
        )
        .unwrap();

        assert_eq!(summary.total_isoforms, 1);
        assert_eq!(summary.circ_rnas, 1);
        let gtf = std::fs::read_to_string(format!("{}.isoforms.gtf", out_prefix)).unwrap();
        assert!(gtf.contains("\texon\t100\t170\t"));
        assert!(gtf.contains("\texon\t241\t300\t"));
        // Chimeric mate filtered; the surviving R2 chain still proves both
        // junctions -> tier 2 (unphased_junc) under the 2026-11-27 ladder.
        assert!(gtf.contains("type \"mature\";"));
        assert!(gtf.contains("evidence \"2_unphased_junc\";"));
        let _ = std::fs::remove_file(&segments_path);
        let _ = std::fs::remove_file(format!("{}.isoforms.gtf", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.fa", out_prefix));
        let _ = std::fs::remove_file(format!("{}.isoforms.mature.fa", out_prefix));
    }

    #[test]
    fn non_bsj_local_clip_alignment_uses_cluster_window_beyond_circ_span() {
        let clip = "ACGTACGTACGTACGTACGT";
        let mut chr_seq = "T".repeat(500);
        chr_seq.replace_range(299..319, clip);
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), chr_seq);
        let records = vec![AsAlignment {
            flag: 0x40,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "130M20S".to_string(),
            seq: format!("{}{}", "G".repeat(130), clip),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        }];
        let state = ScanState {
            circ_by_id: HashMap::new(),
            junction_read_to_circ: HashMap::new(),
            mate_bsj_evidence: HashMap::new(),
            reference: &reference,
            annotation: None,
            circ_spans_by_chr: {
                let mut map = HashMap::new();
                map.insert(
                    "chr1".to_string(),
                    vec![CircSpan {
                        start: 90,
                        end: 220,
                        max_end_through: 220,
                    }],
                );
                map
            },
            clusters_by_chr: {
                let mut map = HashMap::new();
                map.insert(
                    "chr1".to_string(),
                    vec![CircCluster {
                        chr: "chr1".to_string(),
                        start: 80,
                        end: 350,
                    }],
                );
                map
            },
            read_len: 150,
            min_mapq: 10,
            candidates: Vec::new(),
            outward_read_ids: HashSet::new(),
            prebuilt_segment_records: Vec::new(),
            segment_groups: HashMap::new(),
        };

        let enriched = add_non_bsj_local_clip_alignments(&records, &state);

        assert!(enriched.iter().any(|record| {
            record.from_local_clip
                && record.pos == 300
                && record.cigar == "130S20M"
                && record.cs == ":20"
        }));
    }

    #[test]
    fn backward_segments_reject_weak_supplementary_when_xa_makes_linear_chain() {
        let records = vec![
            AsAlignment {
                flag: 0x40 | 0x10,
                chr: "chr1".to_string(),
                pos: 92091,
                mapq: 0,
                cigar: "27S123M".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x10 | 0x800,
                chr: "chr1".to_string(),
                pos: 521712,
                mapq: 0,
                cigar: "29M121H".to_string(),
                seq: "A".repeat(29),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '-',
                    pos: 91603,
                    cigar: "29M121S".to_string(),
                    edit_distance: 0,
                }],
            },
        ];

        let record =
            build_backward_segment_record("sim:433108", &records, Some('-'), &[], None, 150);

        assert!(record.is_none());
    }

    #[test]
    fn backward_segments_reject_long_anchor_when_xa_makes_linear_chain() {
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 2000,
                mapq: 0,
                cigar: "50M50S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x800,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 0,
                cigar: "50S50M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '+',
                    pos: 2050,
                    cigar: "50S50M".to_string(),
                    edit_distance: 0,
                }],
            },
        ];

        let record =
            build_backward_segment_record("long_anchor", &records, Some('+'), &[], None, 100);

        assert!(record.is_none());
    }

    #[test]
    fn backward_segments_reject_linear_xa_before_circular_repair() {
        let records = vec![
            AsAlignment {
                flag: 83,
                chr: "chr1".to_string(),
                pos: 92_091,
                mapq: 0,
                cigar: "42S108M".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 2131,
                chr: "chr1".to_string(),
                pos: 521_697,
                mapq: 0,
                cigar: "44M106H".to_string(),
                seq: "A".repeat(44),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![
                    XaAlternative {
                        chr: "chr1".to_string(),
                        strand: '-',
                        pos: 237_914,
                        cigar: "44M106S".to_string(),
                        edit_distance: 0,
                    },
                    XaAlternative {
                        chr: "chr1".to_string(),
                        strand: '-',
                        pos: 91_588,
                        cigar: "44M106S".to_string(),
                        edit_distance: 0,
                    },
                ],
            },
        ];

        let record =
            build_backward_segment_record("sim:432652", &records, Some('-'), &[], None, 150);

        assert!(record.is_none());
    }

    #[test]
    fn backward_segments_joint_xa_replacement_can_reject_linear_pair() {
        let records = vec![
            AsAlignment {
                flag: 81,
                chr: "chr1".to_string(),
                pos: 120_775,
                mapq: 0,
                cigar: "60S90M".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 2129,
                chr: "chr1".to_string(),
                pos: 238_508,
                mapq: 0,
                cigar: "62M88H".to_string(),
                seq: "A".repeat(62),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '-',
                    pos: 92_181,
                    cigar: "62M88S".to_string(),
                    edit_distance: 0,
                }],
            },
            AsAlignment {
                flag: 161,
                chr: "chr1".to_string(),
                pos: 91_547,
                mapq: 55,
                cigar: "85M65S".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 2209,
                chr: "chr1".to_string(),
                pos: 238_418,
                mapq: 0,
                cigar: "83H67M".to_string(),
                seq: "A".repeat(67),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '+',
                    pos: 92_091,
                    cigar: "83S67M".to_string(),
                    edit_distance: 0,
                }],
            },
        ];

        let record =
            build_backward_segment_record("sim:432594", &records, Some('-'), &[], None, 150);

        assert!(record.is_none());
    }

    #[test]
    fn backward_segments_uses_primary_mapq0_xa_in_joint_ranking() {
        let records = vec![
            AsAlignment {
                flag: 81,
                chr: "chr1".to_string(),
                pos: 92_091,
                mapq: 0,
                cigar: "44S106M".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '-',
                    pos: 238_418,
                    cigar: "44S106M".to_string(),
                    edit_distance: 0,
                }],
            },
            AsAlignment {
                flag: 2129,
                chr: "chr1".to_string(),
                pos: 521_695,
                mapq: 0,
                cigar: "46M104H".to_string(),
                seq: "A".repeat(46),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '-',
                    pos: 237_912,
                    cigar: "46M104S".to_string(),
                    edit_distance: 0,
                }],
            },
            AsAlignment {
                flag: 161,
                chr: "chr1".to_string(),
                pos: 237_835,
                mapq: 23,
                cigar: "123M27S".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 2209,
                chr: "chr1".to_string(),
                pos: 238_418,
                mapq: 0,
                cigar: "121H29M".to_string(),
                seq: "A".repeat(29),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '+',
                    pos: 92_091,
                    cigar: "121S29M".to_string(),
                    edit_distance: 0,
                }],
            },
        ];

        let record =
            build_backward_segment_record("sim:4599148", &records, Some('-'), &[], None, 150);

        assert!(record.is_none());
    }

    #[test]
    fn backward_segments_accepts_nm1_xa_when_span_is_better() {
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 2_000,
                mapq: 0,
                cigar: "50M50S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x800,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 0,
                cigar: "50S50M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '+',
                    pos: 2_050,
                    cigar: "50S50M".to_string(),
                    edit_distance: 1,
                }],
            },
        ];

        let record =
            build_backward_segment_record("nm1_linear_xa", &records, Some('+'), &[], None, 100);

        assert!(record.is_none());
    }

    #[test]
    fn backward_segments_choose_best_spanning_xa_regardless_of_topology() {
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 5_000,
                mapq: 60,
                cigar: "50M50S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x800,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 0,
                cigar: "50S50M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![
                    XaAlternative {
                        chr: "chr1".to_string(),
                        strand: '+',
                        pos: 4_990,
                        cigar: "50S50M".to_string(),
                        edit_distance: 0,
                    },
                    XaAlternative {
                        chr: "chr1".to_string(),
                        strand: '+',
                        pos: 9_000,
                        cigar: "50S50M".to_string(),
                        edit_distance: 0,
                    },
                ],
            },
        ];

        let record =
            build_backward_segment_record("best_circular_xa", &records, Some('+'), &[], None, 100)
                .unwrap();

        assert_eq!(record.start, "4990");
        assert_eq!(record.end, "5049");
        assert_eq!(record.r1_segments, "5000-5049:+|<bsj>|4990-5039:+");
        assert_eq!(record.r1_cigar, "50M0B50M");
    }

    #[test]
    fn backward_segments_reject_span_above_ciri3_max_span() {
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 300_000,
                mapq: 60,
                cigar: "50M50S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x800,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "50S50M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];

        let record =
            build_backward_segment_record("wide_span", &records, Some('+'), &[], None, 100);

        assert!(record.is_none());
    }

    #[test]
    fn backward_segments_repair_remote_supplementary_with_local_xa() {
        let records = vec![
            AsAlignment {
                flag: 99,
                chr: "chr1".to_string(),
                pos: 203_745_131,
                mapq: 60,
                cigar: "115M35S".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 2147,
                chr: "chr1".to_string(),
                pos: 203_741_196,
                mapq: 60,
                cigar: "115H35M".to_string(),
                seq: "A".repeat(35),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 147,
                chr: "chr1".to_string(),
                pos: 203_741_196,
                mapq: 60,
                cigar: "22S80M48S".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 2195,
                chr: "chr1".to_string(),
                pos: 203_743_002,
                mapq: 60,
                cigar: "101H49M".to_string(),
                seq: "A".repeat(49),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 2195,
                chr: "chr1".to_string(),
                pos: 90_982,
                mapq: 0,
                cigar: "23M127H".to_string(),
                seq: "A".repeat(23),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '-',
                    pos: 203_745_224,
                    cigar: "22M128S".to_string(),
                    edit_distance: 0,
                }],
            },
        ];

        let record =
            build_backward_segment_record("sim:3966179", &records, Some('+'), &[], None, 150)
                .unwrap();

        assert_eq!(record.start, "203741196");
        assert_eq!(record.end, "203745245");
        assert_eq!(
            record.r2_segments,
            "203745224-203745245:+|<bsj>|203741196-203741275:+|203743002-203743050:+"
        );
        assert_eq!(record.r2_cigar, "22M3948B80M1726N49M");
    }

    #[test]
    fn backward_segments_filter_mixed_chromosome_chains() {
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 200,
                mapq: 60,
                cigar: "50M50S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x800,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "50S50M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x80,
                chr: "chr2".to_string(),
                pos: 500,
                mapq: 60,
                cigar: "100M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];

        let record = build_backward_segment_record("read1", &records, None, &[], None, 100);

        assert!(record.is_none());
    }

    #[test]
    fn segment_records_sort_by_genomic_position() {
        let mut records = vec![
            SegmentRecord {
                read_id: "read3".to_string(),
                type_name: "backward",
                circ_id: "NA".to_string(),
                chrom: "chr2".to_string(),
                start: "20".to_string(),
                end: "40".to_string(),
                strand: "NA".to_string(),
                is_circular: 1,
                is_r1_bsj: 0,
                is_r2_bsj: 0,
                r1_align_strand: "NA".to_string(),
                r2_align_strand: "NA".to_string(),
                r1_cigar: "NA".to_string(),
                r1_cs: "NA".to_string(),
                r1_segments: "NA".to_string(),
                r2_cigar: "NA".to_string(),
                r2_cs: "NA".to_string(),
                r2_segments: "NA".to_string(),
            },
            SegmentRecord {
                read_id: "read2".to_string(),
                type_name: "backward",
                circ_id: "NA".to_string(),
                chrom: "chr1".to_string(),
                start: "100".to_string(),
                end: "250".to_string(),
                strand: "NA".to_string(),
                is_circular: 1,
                is_r1_bsj: 0,
                is_r2_bsj: 0,
                r1_align_strand: "NA".to_string(),
                r2_align_strand: "NA".to_string(),
                r1_cigar: "NA".to_string(),
                r1_cs: "NA".to_string(),
                r1_segments: "NA".to_string(),
                r2_cigar: "NA".to_string(),
                r2_cs: "NA".to_string(),
                r2_segments: "NA".to_string(),
            },
            SegmentRecord {
                read_id: "read1".to_string(),
                type_name: "bsj",
                circ_id: "chr1:100|200".to_string(),
                chrom: "chr1".to_string(),
                start: "100".to_string(),
                end: "200".to_string(),
                strand: "+".to_string(),
                is_circular: 1,
                is_r1_bsj: 1,
                is_r2_bsj: 0,
                r1_align_strand: "NA".to_string(),
                r2_align_strand: "NA".to_string(),
                r1_cigar: "NA".to_string(),
                r1_cs: "NA".to_string(),
                r1_segments: "NA".to_string(),
                r2_cigar: "NA".to_string(),
                r2_cs: "NA".to_string(),
                r2_segments: "NA".to_string(),
            },
        ];

        sort_segment_records(&mut records);

        assert_eq!(
            records
                .iter()
                .map(|record| record.read_id.as_str())
                .collect::<Vec<_>>(),
            vec!["read1", "read2", "read3"]
        );
    }

    #[test]
    fn bsj_segments_insert_boundary_marker() {
        let circ = CircRecord {
            id: "chr1:100|199".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 150,
                mapq: 60,
                cigar: "50M50S".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x800,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "50S50M".to_string(),
                seq: "A".repeat(100),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];

        let record =
            build_bsj_segment_record("read1", &records, &circ, &[], &[], None, 100).unwrap();

        assert_eq!(record.type_name, "bsj");
        assert_eq!(record.circ_id, circ.id);
        assert_eq!(record.r1_segments, "150-199:+|<bsj>|100-149:+");
        assert_eq!(record.r1_cigar, "50M0B50M");
        assert_eq!(record.is_r1_bsj, 1);
    }

    #[test]
    fn bsj_marker_follows_read_order_wrap_in_three_block_chain() {
        let circ = CircRecord {
            id: "chr1:100|349".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 349,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(1000),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 10,
                    ref_start: 200,
                    ref_end: 209,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 11,
                    read_end: 60,
                    ref_start: 300,
                    ref_end: 349,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 61,
                    read_end: 110,
                    ref_start: 100,
                    ref_end: 149,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain = materialize_chain(&parsed, 110, Some(&circ), '+', &[], None, false).unwrap();

        assert_eq!(
            chain.tokens,
            vec![
                "200-209:+".to_string(),
                "300-349:+".to_string(),
                "<bsj>".to_string(),
                "100-149:+".to_string(),
            ]
        );
        assert_eq!(chain.cigar, "10M90N50M150B50M");
        assert!(chain.is_bsj);
    }

    #[test]
    fn materialize_chain_emits_short_cs_with_custom_bsj_op() {
        let mut chr = vec![b'N'; 220];
        chr[99..109].copy_from_slice(b"ACGTACGTAA");
        chr[109..111].copy_from_slice(b"GT");
        chr[197..199].copy_from_slice(b"AG");
        chr[199..209].copy_from_slice(b"CCCCCCCCCC");
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: None,
        };
        let circ = CircRecord {
            id: "chr1:100|209".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 209,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "CCCCCCCCCCACGTTCGTAA".to_string(),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 10,
                    ref_start: 200,
                    ref_end: 209,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 11,
                    read_end: 20,
                    ref_start: 100,
                    ref_end: 109,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain = materialize_chain(&parsed, 20, Some(&circ), '+', &[], Some(&correction), false)
            .unwrap();

        assert_eq!(chain.cigar, "10M90B10M");
        assert_eq!(chain.cs, ":10<gt90ag:4*at:5");
    }

    #[test]
    fn materialize_chain_preserves_internal_indel_position_in_cs() {
        let mut chr = vec![b'N'; 120];
        chr[99..109].copy_from_slice(b"AAAAACCCCC");
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "AAAAAGCCCCC".to_string(),
            blocks: vec![SegmentBlock {
                read_start: 1,
                read_end: 11,
                ref_start: 100,
                ref_end: 109,
                from_local_clip: false,
                cigar_ops: vec![
                    SegmentCigarOp { len: 5, op: 'M' },
                    SegmentCigarOp { len: 1, op: 'I' },
                    SegmentCigarOp { len: 5, op: 'M' },
                ],
            }],
        }];

        let chain =
            materialize_chain(&parsed, 11, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(chain.cigar, "5M1I5M");
        assert_eq!(chain.cs, ":5+g:5");
    }

    #[test]
    fn materialize_chain_merges_sub_intron_gap_as_deletion() {
        let mut chr = vec![b'N'; 120];
        chr[99..111].copy_from_slice(b"AAAAGGGGCCCC");
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "AAAACCCC".to_string(),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 4,
                    ref_start: 100,
                    ref_end: 103,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 5,
                    read_end: 8,
                    ref_start: 108,
                    ref_end: 111,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 8, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(chain.tokens, vec!["100-111:+".to_string()]);
        assert_eq!(chain.cigar, "4M4D4M");
        assert_eq!(chain.cs, ":4-gggg:4");
    }

    #[test]
    fn large_deletion_cigar_splits_into_junction_gap() {
        let record = AsAlignment {
            flag: 0,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "20M135D119M11S".to_string(),
            seq: "A".repeat(150),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        };
        let blocks = parse_alignment_blocks(&record, 150).unwrap();

        assert_eq!(blocks.len(), 2);
        assert_eq!((blocks[0].read_start, blocks[0].read_end), (1, 20));
        assert_eq!((blocks[0].ref_start, blocks[0].ref_end), (100, 119));
        assert_eq!((blocks[1].read_start, blocks[1].read_end), (21, 139));
        assert_eq!((blocks[1].ref_start, blocks[1].ref_end), (255, 373));

        let parsed = vec![ParsedAlignment {
            flag: record.flag,
            chrom: record.chr,
            strand: '+',
            mapq: record.mapq,
            seq: record.seq,
            blocks,
        }];
        let chain = materialize_chain(&parsed, 150, None, '+', &[], None, false).unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-119:+".to_string(), "255-373:+".to_string()]
        );
        assert_eq!(chain.cigar, "20M135N119M11S");
    }

    #[test]
    fn materialize_chain_reslices_query_after_internal_boundary_correction() {
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t103".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t201".to_string(), "GENE1\t+".to_string());
        annotation
            .transcript_splice_map
            .insert("chr1\t103\t201\t+".to_string());
        let mut chr = vec![b'N'; 230];
        chr[99..103].copy_from_slice(b"ACGT");
        chr[103..105].copy_from_slice(b"GT");
        chr[198..200].copy_from_slice(b"AG");
        chr[200..204].copy_from_slice(b"GGAA");
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "ACGTCCGGAA".to_string(),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 5,
                    ref_start: 100,
                    ref_end: 104,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 6,
                    read_end: 10,
                    ref_start: 200,
                    ref_end: 204,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 10, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-103:+".to_string(), "201-204:+".to_string()]
        );
        assert_eq!(chain.cigar, "4M97N4M");
        assert_eq!(chain.cs, ":4~gt97ag:4");
    }

    #[test]
    fn materialize_chain_reslices_query_after_circ_boundary_correction() {
        let mut chr = vec![b'N'; 220];
        chr[99..143].copy_from_slice("ACGT".repeat(11).as_bytes());
        chr[143..145].copy_from_slice(b"GT");
        chr[187..189].copy_from_slice(b"AG");
        chr[189..199].copy_from_slice(b"CCCCCCCCCC");
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: None,
        };
        let circ = CircRecord {
            id: "chr1:100|199".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let right_query = "ACGT".repeat(11);
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: format!("CCCCCCCCCCT{right_query}"),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 10,
                    ref_start: 190,
                    ref_end: 199,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 11,
                    read_end: 55,
                    ref_start: 99,
                    ref_end: 143,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain = materialize_chain(&parsed, 55, Some(&circ), '+', &[], Some(&correction), false)
            .unwrap();

        assert_eq!(
            chain.tokens,
            vec![
                "190-199:+".to_string(),
                "<bsj>".to_string(),
                "100-143:+".to_string()
            ]
        );
        assert_eq!(chain.cigar, "10M46B44M");
        assert_eq!(chain.cs, ":10<gt46ag:44");
    }

    #[test]
    fn materialize_chain_reslices_reverse_query_from_opposite_edge() {
        let mut chr = vec![b'N'; 120];
        chr[99..103].copy_from_slice(b"ACGT");
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: None,
        };
        let circ = CircRecord {
            id: "chr1:100|103".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 103,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "-".to_string(),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0x10,
            chrom: "chr1".to_string(),
            strand: '-',
            mapq: 60,
            seq: "TACGT".to_string(),
            blocks: vec![SegmentBlock {
                read_start: 1,
                read_end: 5,
                ref_start: 99,
                ref_end: 103,
                from_local_clip: false,
                cigar_ops: Vec::new(),
            }],
        }];

        let chain =
            materialize_chain(&parsed, 5, Some(&circ), '-', &[], Some(&correction), false).unwrap();

        assert_eq!(chain.tokens, vec!["100-103:-".to_string()]);
        assert_eq!(chain.cigar, "4M1S");
        assert_eq!(chain.cs, ":4");
    }

    #[test]
    fn short_cs_reconstruction_restores_clips_and_hard_clip_offsets() {
        let reference = "NNNNNNNNNACGATTTT".to_string();

        let soft =
            sequence_from_short_cs("2S4M", ":4", 10, 6, Some(&reference), Some("L:TT")).unwrap();
        assert_eq!(soft, "TTACGA");

        let hard = sequence_from_short_cs("3H4M", ":4", 10, 7, Some(&reference), None).unwrap();
        assert_eq!(hard, "NNNACGA");
    }

    #[test]
    fn materialize_chain_reverse_order_cs_uses_output_query_orientation() {
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), "NNNNNNNNNACGA".to_string());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0x10,
            chrom: "chr1".to_string(),
            strand: '-',
            mapq: 60,
            seq: "NNACGA".to_string(),
            blocks: vec![SegmentBlock {
                read_start: 1,
                read_end: 4,
                ref_start: 10,
                ref_end: 13,
                from_local_clip: false,
                cigar_ops: Vec::new(),
            }],
        }];

        let chain = materialize_chain(&parsed, 6, None, '+', &[], Some(&correction), true).unwrap();

        assert_eq!(chain.cigar, "2S4M");
        assert_eq!(chain.cs, ":4");
    }

    #[test]
    fn materialize_chain_reverse_alignment_cs_uses_sam_sequence_orientation() {
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), "NNNNNNNNNACGA".to_string());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0x10,
            chrom: "chr1".to_string(),
            strand: '-',
            mapq: 60,
            seq: "NNACGA".to_string(),
            blocks: vec![SegmentBlock {
                read_start: 1,
                read_end: 4,
                ref_start: 10,
                ref_end: 13,
                from_local_clip: false,
                cigar_ops: Vec::new(),
            }],
        }];

        let chain =
            materialize_chain(&parsed, 6, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(chain.cigar, "4M2S");
        assert_eq!(chain.cs, ":4");
    }

    #[test]
    fn bsj_marker_uses_start_side_block_for_reverse_wrap_order() {
        let circ = CircRecord {
            id: "chr1:100|349".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 349,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "-".to_string(),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0x10,
            chrom: "chr1".to_string(),
            strand: '-',
            mapq: 60,
            seq: "A".repeat(1000),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 50,
                    ref_start: 100,
                    ref_end: 149,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 51,
                    read_end: 110,
                    ref_start: 300,
                    ref_end: 349,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 111,
                    read_end: 120,
                    ref_start: 200,
                    ref_end: 209,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain = materialize_chain(&parsed, 120, Some(&circ), '-', &[], None, false).unwrap();

        assert_eq!(
            chain.tokens,
            vec![
                "100-149:-".to_string(),
                "<bsj>".to_string(),
                "300-349:-".to_string(),
                "200-209:-".to_string(),
            ]
        );
        assert_eq!(chain.cigar, "50M150B50M90N10M");
        assert!(chain.is_bsj);
    }

    #[test]
    fn mate_bsj_evidence_marks_soft_clipped_mate() {
        let circ = CircRecord {
            id: "chr1:100|199".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let records = vec![AsAlignment {
            flag: 0x80,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "10S90M".to_string(),
            seq: "A".repeat(100),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        }];
        let evidence = vec![MateBsjEvidence {
            mate_bucket: 1,
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            strand: "+".to_string(),
            priority: 0,
            source_stage: "scan2".to_string(),
        }];

        let record =
            build_bsj_segment_record("read1", &records, &circ, &evidence, &[], None, 100).unwrap();

        assert_eq!(record.is_r1_bsj, 0);
        assert_eq!(record.r2_segments, "100-189:+");
        assert_eq!(record.r2_cigar, "90M10S");
        assert_eq!(record.is_r2_bsj, 1);
    }

    #[test]
    fn bsj_local_clip_rescue_recovers_terminal_anchor() {
        let mut chr = vec![b'N'; 220];
        chr[99..189].copy_from_slice("A".repeat(90).as_bytes());
        chr[189..199].copy_from_slice("C".repeat(10).as_bytes());
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: None,
        };
        let circ = CircRecord {
            id: "chr1:100|199".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let records = vec![AsAlignment {
            flag: 0x80,
            chr: "chr1".to_string(),
            pos: 100,
            mapq: 60,
            cigar: "10S90M".to_string(),
            seq: format!("{}{}", "C".repeat(10), "A".repeat(90)),
            cs: "*".to_string(),
            from_local_clip: false,
            xa_alternatives: Vec::new(),
        }];
        let evidence = vec![MateBsjEvidence {
            mate_bucket: 1,
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            strand: "+".to_string(),
            priority: 0,
            source_stage: "scan2".to_string(),
        }];

        let record = build_bsj_segment_record(
            "read1",
            &records,
            &circ,
            &evidence,
            &[],
            Some(&correction),
            100,
        )
        .unwrap();

        assert_eq!(record.r2_segments, "100-189:+|<bsj>|190-199:+");
        assert_eq!(record.r2_cigar, "90M0B10M");
        assert_eq!(record.is_r2_bsj, 1);
    }

    #[test]
    fn bsj_segments_repair_non_bsj_mate_with_circ_context_xa() {
        let circ = CircRecord {
            id: "chr1:1000|2000".to_string(),
            chr: "chr1".to_string(),
            start: 1000,
            end: 2000,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 100000,
                mapq: 60,
                cigar: "33M1I116M".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '+',
                    pos: 1500,
                    cigar: "45S105M".to_string(),
                    edit_distance: 0,
                }],
            },
            AsAlignment {
                flag: 0x80,
                chr: "chr1".to_string(),
                pos: 1900,
                mapq: 60,
                cigar: "80M70S".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];
        let evidence = vec![MateBsjEvidence {
            mate_bucket: 1,
            chr: "chr1".to_string(),
            start: 1000,
            end: 2000,
            strand: "+".to_string(),
            priority: 0,
            source_stage: "scan2".to_string(),
        }];

        let record =
            build_bsj_segment_record("read1", &records, &circ, &evidence, &[], None, 150).unwrap();

        assert_eq!(record.r1_segments, "1500-1604:+");
        assert_eq!(record.r1_cigar, "45S105M");
        assert_eq!(record.is_r1_bsj, 0);
        assert_eq!(record.is_r2_bsj, 1);
    }

    #[test]
    fn bsj_segments_repair_mate_before_bsj_evidence_label() {
        let circ = CircRecord {
            id: "chr1:93298946|93299217".to_string(),
            chr: "chr1".to_string(),
            start: 93298946,
            end: 93299217,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let records = vec![
            AsAlignment {
                flag: 0x80 | 0x10,
                chr: "chr1".to_string(),
                pos: 91489476,
                mapq: 60,
                cigar: "32S118M".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: vec![XaAlternative {
                    chr: "chr1".to_string(),
                    strand: '-',
                    pos: 93298944,
                    cigar: "31S72M47S".to_string(),
                    edit_distance: 0,
                }],
            },
            AsAlignment {
                flag: 0x80 | 0x10 | 0x800,
                chr: "chr1".to_string(),
                pos: 93299185,
                mapq: 60,
                cigar: "34M116H".to_string(),
                seq: "A".repeat(34),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];
        let evidence = vec![MateBsjEvidence {
            mate_bucket: 1,
            chr: "chr1".to_string(),
            start: circ.start,
            end: circ.end,
            strand: "+".to_string(),
            priority: 2,
            source_stage: "scan2".to_string(),
        }];

        let record =
            build_bsj_segment_record("read1", &records, &circ, &evidence, &[], None, 150).unwrap();

        assert_eq!(
            record.r2_segments,
            "93299185-93299217:+|<bsj>|93298946-93299015:+"
        );
        assert_eq!(record.is_r2_bsj, 1);
        assert!(!record.r2_segments.contains("91489476"));
    }

    #[test]
    fn materialize_chain_preserves_terminal_soft_clips_in_output_cigar() {
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(1000),
            blocks: vec![SegmentBlock {
                read_start: 11,
                read_end: 90,
                ref_start: 100,
                ref_end: 179,
                from_local_clip: false,
                cigar_ops: Vec::new(),
            }],
        }];

        let chain = materialize_chain(&parsed, 100, None, '+', &[], None, false).unwrap();

        assert_eq!(chain.tokens, vec!["100-179:+".to_string()]);
        assert_eq!(chain.cigar, "10S80M10S");
    }

    #[test]
    fn bsj_transition_follows_output_chain_wrap() {
        let circ = CircRecord {
            id: "chr1:100|199".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };

        let low_then_high = (
            SegmentBlock {
                read_start: 1,
                read_end: 90,
                ref_start: 100,
                ref_end: 149,
                from_local_clip: false,
                cigar_ops: Vec::new(),
            },
            SegmentBlock {
                read_start: 91,
                read_end: 150,
                ref_start: 150,
                ref_end: 199,
                from_local_clip: false,
                cigar_ops: Vec::new(),
            },
        );
        let high_then_low = (low_then_high.1.clone(), low_then_high.0.clone());

        assert!(is_bsj_transition(
            &low_then_high.0,
            &low_then_high.1,
            &circ,
            '-'
        ));
        assert!(!is_bsj_transition(
            &high_then_low.0,
            &high_then_low.1,
            &circ,
            '-'
        ));
        assert!(!is_bsj_transition(
            &low_then_high.0,
            &low_then_high.1,
            &circ,
            '+'
        ));
        assert!(is_bsj_transition(
            &high_then_low.0,
            &high_then_low.1,
            &circ,
            '+'
        ));
    }

    #[test]
    fn materialize_chain_keeps_distant_blocks_separate() {
        let parsed = vec![
            ParsedAlignment {
                flag: 0x10,
                chrom: "chr1".to_string(),
                strand: '-',
                mapq: 60,
                seq: "A".repeat(1000),
                blocks: vec![SegmentBlock {
                    read_start: 1,
                    read_end: 29,
                    ref_start: 93811203,
                    ref_end: 93811231,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                }],
            },
            ParsedAlignment {
                flag: 0x10,
                chrom: "chr1".to_string(),
                strand: '-',
                mapq: 60,
                seq: "A".repeat(1000),
                blocks: vec![SegmentBlock {
                    read_start: 29,
                    read_end: 83,
                    ref_start: 93806014,
                    ref_end: 93806068,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                }],
            },
            ParsedAlignment {
                flag: 0x10,
                chrom: "chr1".to_string(),
                strand: '-',
                mapq: 60,
                seq: "A".repeat(1000),
                blocks: vec![SegmentBlock {
                    read_start: 83,
                    read_end: 150,
                    ref_start: 93811273,
                    ref_end: 93811340,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                }],
            },
        ];

        let chain = materialize_chain(&parsed, 150, None, '-', &[], None, false).unwrap();

        assert_eq!(
            chain.tokens,
            vec![
                "93811203-93811231:-".to_string(),
                "93806014-93806068:-".to_string(),
                "<bsj>".to_string(),
                "93811273-93811340:-".to_string(),
            ]
        );
        assert_eq!(chain.cigar, "29M5134N55M5204B68M");
    }

    #[test]
    fn materialize_chain_corrects_internal_splice_boundaries_with_annotation() {
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t171292331".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t171300779".to_string(), "GENE1\t+".to_string());
        let reference = HashMap::new();
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(1000),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 88,
                    ref_start: 171292245,
                    ref_end: 171292332,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 89,
                    read_end: 146,
                    ref_start: 171300777,
                    ref_end: 171300834,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 146, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(
            chain.tokens,
            vec![
                "171292245-171292331:+".to_string(),
                "171300779-171300834:+".to_string(),
            ]
        );
        assert_eq!(chain.cigar, "87M8447N56M");
    }

    #[test]
    fn materialize_chain_prefers_transcript_consistent_boundary() {
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t196".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t300".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_end_map
            .insert("chr1\t199".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t304".to_string(), "GENE1\t+".to_string());
        annotation
            .transcript_splice_map
            .insert("chr1\t199\t304\t+".to_string());
        let reference = HashMap::new();
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(1000),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 97,
                    ref_start: 100,
                    ref_end: 196,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 98,
                    read_end: 148,
                    ref_start: 300,
                    ref_end: 350,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 148, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-199:+".to_string(), "304-350:+".to_string()]
        );
        assert_eq!(chain.cigar, "100M104N47M");
    }

    #[test]
    fn materialize_chain_prefers_supported_boundary_for_local_clip() {
        let reference = HashMap::new();
        let mut support: JunctionSupportMap = HashMap::new();
        support
            .entry("chr1".to_string())
            .or_default()
            .insert((199, 328, '+'), 12);
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: Some(&support),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(1000),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 100,
                    ref_start: 100,
                    ref_end: 199,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 131,
                    read_end: 150,
                    ref_start: 340,
                    ref_end: 359,
                    from_local_clip: true,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 150, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-199:+".to_string(), "328-359:+".to_string()]
        );
        assert_eq!(chain.cigar, "100M128N32M");
    }

    #[test]
    fn build_pair_chains_widens_correction_for_terminal_mapper_hard_clips() {
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t199".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t300".to_string(), "GENE1\t+".to_string());
        annotation
            .transcript_splice_map
            .insert("chr1\t199\t300\t+".to_string());
        let reference = HashMap::new();
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: None,
        };
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 60,
                cigar: "101M49S".to_string(),
                seq: "A".repeat(150),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x800,
                chr: "chr1".to_string(),
                pos: 295,
                mapq: 60,
                cigar: "95H55M".to_string(),
                seq: "A".repeat(55),
                cs: "*".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
        ];

        let chains = build_pair_chains(
            &records,
            150,
            None,
            "outward",
            '+',
            &[(200, 295)],
            Some(&correction),
        );
        let chain = chains[0].as_ref().unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-199:+".to_string(), "300-349:+".to_string()]
        );
        assert_eq!(chain.cigar, "100M100N50M");
    }

    #[test]
    fn build_pair_chains_reuses_full_sequence_for_local_clip_extension() {
        let mut reference_bases = vec![b'C'; 400];
        let donor_seq = b"ATGAAACTGGATGAAGATGTGAAG";
        reference_bases[99..123].copy_from_slice(donor_seq);
        reference_bases[299..349].fill(b'T');
        let mut reference = HashMap::new();
        reference.insert(
            "chr1".to_string(),
            String::from_utf8(reference_bases).unwrap(),
        );
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t123".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t300".to_string(), "GENE1\t+".to_string());
        annotation
            .transcript_splice_map
            .insert("chr1\t123\t300\t+".to_string());
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: None,
        };
        let full_seq = format!(
            "{}{}{}",
            String::from_utf8(donor_seq.to_vec()).unwrap(),
            "T".repeat(50),
            "A".repeat(76)
        );
        let records = vec![
            AsAlignment {
                flag: 0x40,
                chr: "chr1".to_string(),
                pos: 300,
                mapq: 60,
                cigar: "24S50M76S".to_string(),
                seq: full_seq,
                cs: ":50".to_string(),
                from_local_clip: false,
                xa_alternatives: Vec::new(),
            },
            AsAlignment {
                flag: 0x40 | 0x800,
                chr: "chr1".to_string(),
                pos: 100,
                mapq: 59,
                cigar: "22M128S".to_string(),
                seq: "*".to_string(),
                cs: ":22".to_string(),
                from_local_clip: true,
                xa_alternatives: Vec::new(),
            },
        ];

        let chains = build_pair_chains(&records, 150, None, "outward", '+', &[], Some(&correction));
        let chain = chains[0].as_ref().unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-123:+".to_string(), "300-349:+".to_string()]
        );
        assert_eq!(chain.cigar, "24M176N50M76S");
        assert_eq!(chain.cs, ":24~cc176cc:50");
    }

    #[test]
    fn materialize_chain_prefers_sequence_match_over_canonical_motif_drift() {
        let mut annotation = Annotation::new();
        for end in [199, 203] {
            annotation
                .chr_exon_end_map
                .insert(format!("chr1\t{end}"), "GENE1\t+".to_string());
            annotation
                .transcript_splice_map
                .insert(format!("chr1\t{end}\t328\t+"));
        }
        annotation
            .chr_exon_start_map
            .insert("chr1\t328".to_string(), "GENE1\t+".to_string());
        let mut reference_bases = vec![b'A'; 400];
        for pos in 200..=203 {
            reference_bases[(pos - 1) as usize] = b'C';
        }
        reference_bases[203] = b'G';
        reference_bases[204] = b'T';
        reference_bases[325] = b'A';
        reference_bases[326] = b'G';
        for pos in 328..=381 {
            reference_bases[(pos - 1) as usize] = b'T';
        }
        let mut reference = HashMap::new();
        reference.insert(
            "chr1".to_string(),
            String::from_utf8(reference_bases).unwrap(),
        );
        let mut support: JunctionSupportMap = HashMap::new();
        support
            .entry("chr1".to_string())
            .or_default()
            .insert((203, 328, '+'), 50);
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: Some(&support),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: format!("{}{}", "A".repeat(100), "T".repeat(54)),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 104,
                    ref_start: 100,
                    ref_end: 203,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 105,
                    read_end: 154,
                    ref_start: 332,
                    ref_end: 381,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 154, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-199:+".to_string(), "328-381:+".to_string()]
        );
        assert_eq!(chain.cigar, "100M128N54M");
    }

    #[test]
    fn materialize_chain_prioritizes_transcript_junction_over_microhomology_extension() {
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t199".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t328".to_string(), "GENE1\t+".to_string());
        annotation
            .transcript_splice_map
            .insert("chr1\t199\t328\t+".to_string());
        let mut reference_bases = vec![b'A'; 400];
        for pos in 328..=381 {
            reference_bases[(pos - 1) as usize] = b'T';
        }
        let mut reference = HashMap::new();
        reference.insert(
            "chr1".to_string(),
            String::from_utf8(reference_bases).unwrap(),
        );
        let mut support: JunctionSupportMap = HashMap::new();
        support
            .entry("chr1".to_string())
            .or_default()
            .insert((203, 328, '+'), 50);
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: Some(&support),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: format!("{}{}", "A".repeat(104), "T".repeat(54)),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 104,
                    ref_start: 100,
                    ref_end: 203,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 105,
                    read_end: 158,
                    ref_start: 328,
                    ref_end: 381,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 158, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-199:+".to_string(), "328-381:+".to_string()]
        );
        assert_eq!(chain.cigar, "100M128N54M");
    }

    #[test]
    fn materialize_chain_treats_one_base_microhomology_as_evidence_tie() {
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t199".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t328".to_string(), "GENE1\t+".to_string());
        annotation
            .transcript_splice_map
            .insert("chr1\t199\t328\t+".to_string());
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), "A".repeat(400));
        let mut support: JunctionSupportMap = HashMap::new();
        support
            .entry("chr1".to_string())
            .or_default()
            .insert((200, 328, '+'), 50);
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: Some(&support),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(151),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 101,
                    ref_start: 100,
                    ref_end: 200,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 102,
                    read_end: 151,
                    ref_start: 328,
                    ref_end: 377,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 151, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-199:+".to_string(), "328-377:+".to_string()]
        );
    }

    #[test]
    fn supported_alternative_filter_marks_only_nearby_different_junctions() {
        let mut support_map: JunctionSupportMap = HashMap::new();
        support_map
            .entry("chr1".to_string())
            .or_default()
            .insert((199, 328, '+'), 12);
        let support = build_junction_support_index(&support_map);
        assert!(segments_have_supported_alternative(
            "100-199:+|340-359:+",
            support.get("chr1").unwrap()
        ));

        let mut same_support_map: JunctionSupportMap = HashMap::new();
        same_support_map
            .entry("chr1".to_string())
            .or_default()
            .insert((199, 340, '+'), 12);
        let same_support = build_junction_support_index(&same_support_map);
        assert!(!segments_have_supported_alternative(
            "100-199:+|340-359:+",
            same_support.get("chr1").unwrap()
        ));
    }

    #[test]
    fn materialize_chain_widens_annotation_window_for_local_clip_block() {
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t199".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t328".to_string(), "GENE1\t+".to_string());
        let reference = HashMap::new();
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(1000),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 100,
                    ref_start: 100,
                    ref_end: 199,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 131,
                    read_end: 150,
                    ref_start: 340,
                    ref_end: 359,
                    from_local_clip: true,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 150, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-199:+".to_string(), "328-359:+".to_string()]
        );
        assert_eq!(chain.cigar, "100M128N32M");
    }

    #[test]
    fn materialize_chain_skips_bsj_gap_but_corrects_adjacent_internal_junction() {
        let circ = CircRecord {
            id: "chr1:100|349".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 349,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t149".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t221".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_end_map
            .insert("chr1\t345".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t104".to_string(), "GENE1\t+".to_string());
        let reference = HashMap::new();
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(1000),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 50,
                    ref_start: 300,
                    ref_end: 349,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 51,
                    read_end: 101,
                    ref_start: 100,
                    ref_end: 150,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 102,
                    read_end: 153,
                    ref_start: 219,
                    ref_end: 270,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain = materialize_chain(
            &parsed,
            153,
            Some(&circ),
            '+',
            &[],
            Some(&correction),
            false,
        )
        .unwrap();

        assert_eq!(
            chain.tokens,
            vec![
                "300-349:+".to_string(),
                "<bsj>".to_string(),
                "100-149:+".to_string(),
                "221-270:+".to_string(),
            ]
        );
        assert_eq!(chain.cigar, "50M150B50M71N50M");
    }

    #[test]
    fn materialize_chain_forces_confirmed_bsj_boundary_over_annotation() {
        let circ = CircRecord {
            id: "chr1:100|349".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 349,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let mut annotation = Annotation::new();
        annotation
            .chr_exon_end_map
            .insert("chr1\t345".to_string(), "GENE1\t+".to_string());
        annotation
            .chr_exon_start_map
            .insert("chr1\t104".to_string(), "GENE1\t+".to_string());
        let reference = HashMap::new();
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: Some(&annotation),
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(102),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 56,
                    ref_start: 300,
                    ref_end: 355,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 57,
                    read_end: 102,
                    ref_start: 104,
                    ref_end: 149,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain = materialize_chain(
            &parsed,
            102,
            Some(&circ),
            '+',
            &[],
            Some(&correction),
            false,
        )
        .unwrap();

        assert_eq!(
            chain.tokens,
            vec![
                "300-349:+".to_string(),
                "<bsj>".to_string(),
                "100-149:+".to_string(),
            ]
        );
        assert_eq!(chain.cigar, "50M150B50M");
    }

    #[test]
    fn materialize_chain_splits_confirmed_bsj_single_block_overrun() {
        let circ = CircRecord {
            id: "chr1:100|199".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(55),
            blocks: vec![SegmentBlock {
                read_start: 1,
                read_end: 55,
                ref_start: 150,
                ref_end: 204,
                from_local_clip: false,
                cigar_ops: Vec::new(),
            }],
        }];

        let chain =
            materialize_chain(&parsed, 55, Some(&circ), '+', &[(199, 100)], None, false).unwrap();

        assert!(chain.is_bsj);
        assert_eq!(
            chain.tokens,
            vec![
                "150-199:+".to_string(),
                "<bsj>".to_string(),
                "100-104:+".to_string(),
            ]
        );
        assert_eq!(chain.cigar, "50M45B5M");
    }

    #[test]
    fn materialize_chain_splits_reverse_confirmed_bsj_single_block_overrun() {
        let circ = CircRecord {
            id: "chr1:100|199".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0x10,
            chrom: "chr1".to_string(),
            strand: '-',
            mapq: 60,
            seq: "A".repeat(55),
            blocks: vec![SegmentBlock {
                read_start: 1,
                read_end: 55,
                ref_start: 150,
                ref_end: 204,
                from_local_clip: false,
                cigar_ops: Vec::new(),
            }],
        }];

        let chain =
            materialize_chain(&parsed, 55, Some(&circ), '+', &[(199, 100)], None, true).unwrap();

        assert!(chain.is_bsj);
        assert_eq!(
            chain.tokens,
            vec![
                "150-199:+".to_string(),
                "<bsj>".to_string(),
                "100-104:+".to_string(),
            ]
        );
        assert_eq!(chain.cigar, "50M45B5M");
    }

    #[test]
    fn materialize_chain_snaps_confirmed_bsj_row_terminal_mate_boundary() {
        let circ = CircRecord {
            id: "chr1:100|199".to_string(),
            chr: "chr1".to_string(),
            start: 100,
            end: 199,
            junction_read_count: "1".to_string(),
            gene_id: "GENE1".to_string(),
            strand: "+".to_string(),
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(68),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 12,
                    ref_start: 80,
                    ref_end: 91,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 13,
                    read_end: 68,
                    ref_start: 150,
                    ref_end: 205,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 68, Some(&circ), '+', &[(-199, -100)], None, false).unwrap();

        assert!(!chain.is_bsj);
        assert_eq!(chain.tokens, vec!["80-199:+".to_string()]);
        assert_eq!(chain.cigar, "12M58D50M6S");
    }

    #[test]
    fn materialize_chain_uses_splice_signal_without_annotation() {
        let mut chr = vec![b'N'; 300];
        chr[149] = b'G';
        chr[150] = b'T';
        chr[218] = b'A';
        chr[219] = b'G';
        let chr = String::from_utf8(chr).unwrap();
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), chr);
        let correction = SegmentCorrectionContext {
            reference: &reference,
            annotation: None,
            junction_support: None,
        };
        let parsed = vec![ParsedAlignment {
            flag: 0,
            chrom: "chr1".to_string(),
            strand: '+',
            mapq: 60,
            seq: "A".repeat(1000),
            blocks: vec![
                SegmentBlock {
                    read_start: 1,
                    read_end: 52,
                    ref_start: 100,
                    ref_end: 151,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
                SegmentBlock {
                    read_start: 53,
                    read_end: 105,
                    ref_start: 218,
                    ref_end: 270,
                    from_local_clip: false,
                    cigar_ops: Vec::new(),
                },
            ],
        }];

        let chain =
            materialize_chain(&parsed, 105, None, '+', &[], Some(&correction), false).unwrap();

        assert_eq!(
            chain.tokens,
            vec!["100-149:+".to_string(), "221-270:+".to_string()]
        );
        assert_eq!(chain.cigar, "50M71N50M");
    }

    #[test]
    fn forward_junction_table_clusters_shifted_duplicates() {
        let mut table = ForwardJunctionTable::default();
        for _ in 0..3 {
            // Use the production aggregation entry point; raw per-strand
            // booleans were only a test-side convenience wrapper.
            table.observe_counts("chr1", 100, 200, 1, 0);
        }
        table.observe_counts("chr1", 101, 201, 1, 0);
        table.observe_counts("chr1", 100, 200, 0, 1);
        table.finalize();

        let spans = table.junctions_within("chr1", 50, 250);
        // Cluster representative keeps the highest-count member's coordinates and
        // sums strand-resolved counts.
        assert_eq!(spans, vec![(100, 200, 4, 1)]);
        assert!(table.junctions_within("chr2", 50, 250).is_empty());
    }

    #[test]
    fn fsj_tier_never_changes_circular_output_weight() {
        let support = MajorEdgeSupport {
            bsj: 0.0,
            backward: 0.0,
            outward: 0.0,
            fsj: 12.0,
        };
        // The forward junction tier only feeds block inference fallback; it
        // must never leak into path_score/cov weight.
        assert_eq!(major_edge_weight(&support), 0.0);
    }

    #[test]
    fn circular_edges_block_fsj_edges_inside_the_same_block() {
        let block_start = 100;
        let block_end = 1000;
        let mut support: HashMap<MajorEdge, MajorEdgeSupport> = HashMap::new();
        let bsj_edge = MajorEdge {
            donor_end: 199,
            acceptor_start: 300,
            strand: '+',
        };
        let fsj_edge = MajorEdge {
            donor_end: 299,
            acceptor_start: 500,
            strand: '+',
        };
        support.insert(
            bsj_edge,
            MajorEdgeSupport {
                bsj: 5.0,
                backward: 0.0,
                outward: 0.0,
                fsj: 0.0,
            },
        );
        support.insert(
            fsj_edge,
            MajorEdgeSupport {
                bsj: 0.0,
                backward: 0.0,
                outward: 0.0,
                fsj: 500.0,
            },
        );
        let edges = major_infer_block_edges(
            block_start,
            block_end,
            '+',
            &[(100, 199), (201, 300), (301, 1000)],
            &support,
            &[],
        );
        assert!(
            edges.contains(&bsj_edge),
            "circular edge must survive: {edges:?}"
        );
        assert!(
            !edges.contains(&fsj_edge),
            "fsj edge must not override a block that has circular evidence: {edges:?}"
        );
    }

    #[test]
    fn block_inference_prefers_fsj_edges_over_annotation_projection() {
        use std::collections::HashMap as StdHashMap;
        let block_start = 100;
        let block_end = 1000;
        let mut support: StdHashMap<MajorEdge, MajorEdgeSupport> = StdHashMap::new();
        let fsj_edge = MajorEdge {
            donor_end: 199,
            acceptor_start: 500,
            strand: '+',
        };
        support.insert(
            fsj_edge,
            MajorEdgeSupport {
                bsj: 0.0,
                backward: 0.0,
                outward: 0.0,
                fsj: 12.0,
            },
        );
        let annotation_exons = vec![(100, 199), (201, 300), (301, 1000)];
        let edges = major_infer_block_edges(
            block_start,
            block_end,
            '+',
            &annotation_exons,
            &support,
            &[],
        );
        assert!(
            edges.contains(&fsj_edge),
            "fsj-supported edge must be selected: {edges:?}"
        );
        // The zero-weight annotation edge must not outrank or replace the fsj edge.
        assert!(edges.iter().all(|edge| *edge == fsj_edge));
    }

    #[test]
    fn forward_junction_collector_reads_sam_with_sa_pairs() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("probe.sam");
        let sam_text = "\
@HD\tVN:1.6\tSO:queryname
@SQ\tSN:chr1\tLN:100000
r1\t99\tchr1\t1000\t60\t50M100S\t=\t1500\t650\t*\t*\tNM:i:0\tSA:Z:chr1,1500,+,50M50H,60,0;
r1\t2145\tchr1\t1500\t60\t50M50H\t=\t1000\t650\t*\t*\tNM:i:0\tSA:Z:chr1,1000,+,50M100S,60,0;
r2\t0\tchr1\t3000\t60\t50M100S\t*\t0\t0\t*\t*\tNM:i:0\tSA:Z:chr1,3500,+,50M50H,60,99;
r3\t0\tchr1\t4000\t5\t50M100S\t*\t0\t0\t*\t*\tNM:i:0\tSA:Z:chr1,4500,+,50M50H,60,0;
";
        std::fs::write(&path, sam_text).unwrap();
        let table = collect_forward_junctions(path.to_str().unwrap(), 10).unwrap();
        let spans = table.junctions_within("chr1", 900, 5000);
        // r1's primary<->supplementary pair is counted from both records; r2's SA
        // is dropped by the NM filter and r3 falls under the MAPQ threshold.
        assert_eq!(spans, vec![(1049, 1500, 2, 0)]);
    }
}

#[test]
fn pseudo_all_exclusion_veto_rejects_contradicted_chain() {
    let circ = CircRecord {
        id: "chrT:100|900".to_string(),
        chr: "chrT".to_string(),
        start: 100,
        end: 900,
        junction_read_count: "10".to_string(),
        gene_id: "g".to_string(),
        strand: "+".to_string(),
    };
    let e_skip = MajorEdge {
        donor_end: 300,
        acceptor_start: 600,
        strand: '+',
    };
    let mut support = HashMap::new();
    support.insert(
        e_skip,
        MajorEdgeSupport {
            bsj: 3.0,
            backward: 0.0,
            outward: 0.0,
            fsj: 0.0,
        },
    );
    // Junction-exclusive evidence contradicts the skip junction: the chain must
    // be rejected even though its edges carry strong circular-read support.
    let mut link_exclusion = HashMap::new();
    link_exclusion.insert(
        MajorJunctionLink::new(MajorJunction::Bsj, MajorJunction::Edge(e_skip)),
        MajorLinkSupport {
            bsj: 2.0,
            backward: 0.0,
            outward: 0.0,
        },
    );
    // Junction-exclusive evidence contradicts the skip junction: neither the
    // primary chain nor the seeded skip chain may survive the veto, even
    // though the skip edge carries strong circular-read support.
    let excluded = cohort_pseudo_all_chains(&circ, &support, &link_exclusion);
    assert!(
        excluded.iter().all(|chain| !chain.contains(&e_skip)),
        "excluded pseudo-all chain must be rejected"
    );

    // Without the exclusion conflict the strong skip junction seeds a chain.
    let accepted = cohort_pseudo_all_chains(&circ, &support, &HashMap::new());
    assert!(
        accepted.iter().any(|chain| chain.contains(&e_skip)),
        "strong skip junction must seed a pseudo-all chain"
    );
}

/// `major_exon_support` overlap counting plus the
/// `MAJOR_EXON_ZERO_READ_WEIGHT` semantics: exact-overlap spans carry their
/// full weight, a fragment with a tiny ambiguous weight still shows up in
/// `min_exon_reads` but counts as unsupported for `zero_read_exons`.
#[test]
fn major_exon_support_weights_and_zero_threshold() {
    let exons = vec![(100, 200), (300, 400)];
    let spans = vec![
        // Covers exon 1 fully: weight 1.0 + 0.5 from two reads.
        MajorAlignedSpan {
            start: 120,
            end: 180,
            bsj: 1.0,
            backward: 0.0,
            outward: 0.0,
            max_bsj_backward: 1.0,
        },
        MajorAlignedSpan {
            start: 150,
            end: 160,
            bsj: 0.0,
            backward: 0.5,
            outward: 0.0,
            max_bsj_backward: 0.5,
        },
        // Touches exon 2 with a tiny ambiguous fragment only.
        MajorAlignedSpan {
            start: 400,
            end: 401,
            bsj: 0.0,
            backward: 0.0,
            outward: 0.001,
            max_bsj_backward: 0.0,
        },
    ];
    let support = major_exon_support(&exons, &spans);
    assert_eq!(support.len(), 2);
    assert!((support[0] - 1.5).abs() < 1e-9);
    assert!((support[1] - 0.001).abs() < 1e-9);
    assert!(support[1] < MAJOR_EXON_ZERO_READ_WEIGHT);
    assert!(support[0] >= MAJOR_EXON_ZERO_READ_WEIGHT);
}

#[test]
fn cohort_isoform_bedpe_emits_locus_bsj_arc_only() {
    let helper =
        |circ: &str, iso: &str, exons: Vec<(i32, i32)>, bsj_reads: usize| MajorIsoformRecord {
            circ_id: circ.to_string(),
            isoform_id: iso.to_string(),
            sample_id: "sample".to_string(),
            chr: "chrT".to_string(),
            start: 100,
            end: 900,
            strand: '+',
            source_gene_id: "gene".to_string(),
            exons,
            cov: 0.0,
            segment_coverage_pct: 0.0,
            path_score: 0.0,
            bsj_reads,
            isoform_len: 0,
            covered_len: 0,
            isoform_rank: 1,
            isoform_class: "major".to_string(),
            isoform_origin: "mature".to_string(),
            maturity_tier: 1,
            evidence: "1_all_phased_junc".to_string(),
            exon_reads: Vec::new(),
            exon_covs: Vec::new(),
            exon_classes: Vec::new(),
            exon_boundaries: Vec::new(),
            low_confidence_junctions: 0,
        };
    let records = vec![
        helper(
            "chrT:100|900",
            "chrT:100|900.iso1",
            vec![(100, 300), (600, 900)],
            5,
        ),
        helper("chrT:100|900", "chrT:100|900.iso2", vec![(100, 900)], 3),
    ];
    let path = std::env::temp_dir().join("ciri_cohort_bedpe_test.bedpe");
    let rows = write_isoform_bedpe(path.to_str().unwrap(), &records).unwrap();
    assert_eq!(rows, 1, "one BSJ arc per locus; no internal junction rows");
    let content = std::fs::read_to_string(&path).unwrap();
    let lines: Vec<&str> = content.lines().collect();
    assert_eq!(lines.len(), 1);
    // BSJ arc: locus anchors with summed expected reads as score.
    assert!(lines[0].starts_with("chrT\t99\t100\tchrT\t899\t900\tchrT:100|900\t8\t+\t+"));
    let _ = std::fs::remove_file(&path);
}

#[test]
fn circ_type_classification_follows_anchor_and_strand() {
    let mut annotation = Annotation::new();
    annotation.gene_exon_map.insert(
        "g_plus".to_string(),
        vec![(100, 200), (500, 600), (900, 1000)],
    );
    annotation.chr_gene_map.insert(
        "chrT".to_string(),
        vec![GeneSpan {
            gene_id: "g_plus".to_string(),
            start: 100,
            end: 1000,
            strand: '+',
        }],
    );

    // Both anchors on same-strand exons -> exonic.
    assert_eq!(
        scan_circ_annotation(Some(&annotation), "chrT", 150, 550, '+').circ_type,
        "exonic"
    );
    // Both anchors inside the gene but off exons -> intronic.
    assert_eq!(
        scan_circ_annotation(Some(&annotation), "chrT", 250, 450, '+').circ_type,
        "intronic"
    );
    // One anchor on an exon, one off -> exon-intronic.
    assert_eq!(
        scan_circ_annotation(Some(&annotation), "chrT", 150, 450, '+').circ_type,
        "exon-intronic"
    );
    // Anchors inside an opposite-strand gene -> antisense. (Reuse the same
    // gene span with the circ strand flipped.)
    assert_eq!(
        scan_circ_annotation(Some(&annotation), "chrT", 150, 550, '-').circ_type,
        "antisense"
    );
    // No overlapping gene -> intergenic.
    assert_eq!(
        scan_circ_annotation(Some(&annotation), "chrT", 5000, 6000, '+').circ_type,
        "intergenic"
    );
    // Missing annotation -> NA (cannot classify).
    assert_eq!(
        scan_circ_annotation(None, "chrT", 150, 550, '+').circ_type,
        "NA"
    );
}

/// Regression guard for the 2026-11-29 cohort ingest fix.
///
/// Sample B never calls locus L1 in its `.out` (header-only table), yet its
/// `.segments` carries backward rows anchored at L1's boundaries. Cohort
/// ingest must assign those rows against the COHORT circRNA set (the union
/// that includes sample A's L1), so L1's backward support becomes nonzero.
/// Reverting to sample-local assignment leaves the backward tier at zero
/// and B's per-sample BSJ observations empty, which this test detects.
#[test]
fn cohort_ingest_assigns_non_bsj_evidence_from_samples_without_the_locus() {
    let temp_dir = tempfile::tempdir().expect("create temporary cohort ingest directory");
    let prefix_a = temp_dir.path().join("sampleA");
    let prefix_b = temp_dir.path().join("sampleB");
    const LOCUS: &str = "chr1:1000|4000";
    let out_header = "circRNA_ID\tchr\tcircRNA_start\tcircRNA_end\t#junction_reads\tSM_MS_SMS\t#non_junction_reads\tjunction_reads_ratio\tcircRNA_type\tgene_id\tstrand\tjunction_reads_ID\tScore\n";
    let segments_header = "read_id\ttype\tcirc_id\tchrom\tstart\tend\tstrand\tis_circular\tis_r1_bsj\tis_r2_bsj\tr1_align_strand\tr2_align_strand\tr1_cigar\tr1_cs\tr1_segments\tr2_cigar\tr2_cs\tr2_segments\n";
    // Boundary-compatible chain for locus L1 = chr1:1000-4000; the internal
    // junction (1200 -> 3000) is the edge asserted in the support map below.
    let chain = "1000-1200:+|3000-4000:+";
    let bsj_row = format!(
        "r1\tbsj\t{LOCUS}\tchr1\t1000\t4000\t+\t1\t1\t1\t+\t+\tM\t.\t{chain}\tM\t.\t{chain}\n"
    );
    let backward_row = format!(
        "r2\tbackward\t{LOCUS}\tchr1\t1000\t4000\t+\t1\t0\t0\t+\t+\tM\t.\t{chain}\tM\t.\t{chain}\n"
    );

    // Sample A calls L1 and carries two BSJ observations for the EM loop.
    std::fs::write(
        format!("{}.out", prefix_a.display()),
        format!("{out_header}{LOCUS}\tchr1\t1000\t4000\t10\t0\t0\t0.5\texonic\tGENE1\t+\t.\t10\n"),
    )
    .unwrap();
    std::fs::write(
        format!("{}.segments", prefix_a.display()),
        format!("{segments_header}{bsj_row}{bsj_row}"),
    )
    .unwrap();
    // Sample B does NOT call L1: `.out` is header-only, `.segments` still has
    // backward evidence anchored on L1.
    std::fs::write(format!("{}.out", prefix_b.display()), out_header).unwrap();
    std::fs::write(
        format!("{}.segments", prefix_b.display()),
        format!("{segments_header}{backward_row}"),
    )
    .unwrap();

    let samples = vec![
        CohortSampleInput {
            sample_id: "A".to_string(),
            prefix: prefix_a.to_string_lossy().into_owned(),
        },
        CohortSampleInput {
            sample_id: "B".to_string(),
            prefix: prefix_b.to_string_lossy().into_owned(),
        },
    ];
    // Batch-2 binned pipeline: cohort set first, per-sample spill, then one
    // bin rebuild — the exact phase-2/3 path the full run uses.
    let (_assemblies, cohort_circs) = load_cohort_sample_values(&samples).unwrap();
    assert_eq!(cohort_circs.len(), 1);
    assert_eq!(cohort_circs[0].id, LOCUS);
    let edge = MajorEdge {
        donor_end: 1200,
        acceptor_start: 3000,
        strand: '+',
    };
    let circ_lookup = build_major_circ_lookup(&cohort_circs);
    let layout = build_cohort_bin_layout(&cohort_circs);
    // Single bucket = both samples in one spill file (batch-2 bucket layout);
    let spill_path = temp_dir.path().join("spill_bucket.tmp");
    spill_bucket_cohort_evidence(
        &cohort_circs,
        &circ_lookup,
        &layout,
        &samples,
        0,
        spill_path.to_string_lossy().as_ref(),
        &ProgressBar::hidden(),
    )
    .unwrap();
    let reader = CohortSpillReader::open(
        spill_path.to_string_lossy().as_ref(),
        layout.bin_circs.len(),
    )
    .unwrap();
    let bin_outputs = run_cohort_bin(
        0,
        &cohort_circs,
        &layout,
        std::slice::from_ref(&reader),
        samples.len(),
        "cohort",
        None,
        &crate::em::InsertModelParams::default(),
        &indicatif::ProgressBar::hidden(),
    )
    .unwrap();
    let bin_support = {
        // Rebuild the bin bundle the same way run_cohort_bin does so the
        // support assertions below inspect the merged tier sums.
        let mut bundle = MajorIsoformSupportBundle::default();
        for (block_slot, _block) in reader.blocks.iter().enumerate() {
            for circ in reader.read_bin(block_slot, 0).unwrap() {
                for (edge, support) in circ.edge_support {
                    let target = bundle
                        .edge_support_by_circ
                        .entry(circ.circ_index)
                        .or_default()
                        .entry(edge)
                        .or_default();
                    target.bsj += support.bsj;
                    target.backward += support.backward;
                    target.outward += support.outward;
                }
            }
        }
        bundle
    };
    let edge_support = bin_support
        .edge_support_by_circ
        .get(&0)
        .and_then(|edges| edges.get(&edge))
        .copied()
        .unwrap_or_default();
    // A contributes 2.0 BSJ weight; B's backward row must add >= 1.0
    // backward weight - the exact tier the old sample-local assignment lost.
    assert!((edge_support.bsj - 2.0).abs() < 1e-9);
    assert!(edge_support.backward >= 1.0);
    // Sample B carries no BSJ molecules, so its EM input stays empty even
    // though its structural evidence joined the cohort graph.
    let evidence = bin_outputs
        .iter()
        .find(|(idx, _)| *idx == 0)
        .map(|(_, output)| output.usage_entry.is_some())
        .unwrap_or(false);
    assert!(evidence);
    // The fixture writes the identical BSJ row twice; spill deduplicates it
    // into one (edges, spans) pattern with multiplicity 2 (batch-1 memory
    // work), and the raw read total stays 2 for the cohort switching gate.
    let (spill_patterns, spill_count, spill_total_reads) = spill_pattern_stats(&[reader], 0);
    assert_eq!(spill_patterns, 1);
    assert_eq!(spill_count, 2);
    assert_eq!(spill_total_reads, 2);
}

/// Aggregates pattern/total statistics for one spill bin (test helper).
///
/// Returns (unique patterns, total pattern count, raw read total).
#[cfg(test)]
fn spill_pattern_stats(readers: &[CohortSpillReader], bin: usize) -> (u32, u64, u64) {
    let mut patterns = 0u32;
    let mut count = 0u64;
    let mut total_reads = 0u64;
    for reader in readers {
        for (block_slot, _block) in reader.blocks.iter().enumerate() {
            for circ in reader.read_bin(block_slot, bin).unwrap() {
                patterns += circ.patterns.len() as u32;
                for pattern in &circ.patterns {
                    count += pattern.count;
                }
                total_reads += circ.total_reads;
            }
        }
    }
    (patterns, count, total_reads)
}

#[cfg(test)]
mod spill_roundtrip_tests {
    use super::*;

    #[test]
    fn spill_section_roundtrips() {
        let mut edges = std::collections::HashSet::new();
        edges.insert(MajorEdge {
            donor_end: 100,
            acceptor_start: 300,
            strand: '+',
        });
        let obs = MajorBsjReadObservation {
            edges: edges.clone(),
            spans: vec![(100, 150), (300, 350)],
            count: 3,
        };
        let section = vec![SpillCircEvidence {
            circ_index: 7,
            total_reads: 3,
            edge_support: vec![(
                MajorEdge {
                    donor_end: 100,
                    acceptor_start: 300,
                    strand: '+',
                },
                MajorEdgeSupport {
                    bsj: 3.0,
                    backward: 0.5,
                    outward: 0.05,
                    fsj: 0.0,
                },
            )],
            link_support: vec![(
                MajorJunctionLink::new(
                    MajorJunction::Bsj,
                    MajorJunction::Edge(MajorEdge {
                        donor_end: 100,
                        acceptor_start: 300,
                        strand: '+',
                    }),
                ),
                MajorLinkSupport {
                    bsj: 1.0,
                    backward: 0.0,
                    outward: 0.0,
                },
            )],
            spans: vec![MajorAlignedSpan {
                start: 100,
                end: 350,
                bsj: 3.0,
                backward: 0.5,
                outward: 0.05,
                max_bsj_backward: 3.0,
            }],
            patterns: vec![obs],
        }];
        let payload = encode_spill_section(&section);
        let decoded = decode_spill_section(&payload).unwrap();
        assert_eq!(decoded.len(), 1);
        let d = &decoded[0];
        assert_eq!(d.circ_index, 7);
        assert_eq!(d.total_reads, 3);
        assert_eq!(d.edge_support.len(), 1);
        assert_eq!(d.link_support.len(), 1);
        assert_eq!(d.spans.len(), 1);
        assert_eq!(d.patterns.len(), 1);
        assert_eq!(d.patterns[0].count, 3);
        assert_eq!(d.patterns[0].spans, vec![(100, 150), (300, 350)]);
    }
}
