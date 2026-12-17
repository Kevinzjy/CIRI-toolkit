//! Utility module: Common bioinformatics and string processing functions.
//!
//! This module provides the `AlignmentRecord` abstraction and helper functions
//! like reverse complementation and memory unit parsing.

use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::ffi::OsString;
use std::fmt::Write as FmtWrite;
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use anyhow::{Context, Result};

/// One naturally ordered component of a chromosome name.
///
/// `Number` deliberately precedes `Text` in the enum so digit-led tokens are
/// always ordered before letter-led tokens at the same position. This matches
/// the requested human-readable convention without assigning fixed ranks to
/// chromosome letters such as `X`, `Y`, `M`, or `MT`.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
enum NaturalToken {
    /// A contiguous ASCII-digit run.
    ///
    /// `(trimmed_len, trimmed_digits)` compares an arbitrary-length integer
    /// exactly (shorter positive numbers first, then digit strings). `raw_len`
    /// only distinguishes numerically equal spellings such as `01` and `1`,
    /// keeping the token total order deterministic.
    Number {
        trimmed_len: usize,
        trimmed_digits: String,
        raw_len: usize,
    },
    /// A contiguous non-digit run.
    ///
    /// Lowercase text provides case-insensitive alphabetic order; raw text is
    /// a deterministic tie-breaker for names differing only by case.
    Text { lower: String, raw: String },
}

/// Total order key for human-readable chromosome-name sorting.
///
/// `group` separates digit-led names, `chr`-prefixed letter-led names, and
/// unprefixed letter-led names/scaffolds. `raw` is the final exact identity
/// tie-breaker, so two distinct chromosome strings can never collide in a
/// `BTreeMap` or produce an equal comparator result.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct HumanChromSortKey {
    /// Digit-led: `0`; `chr`-prefixed letter-led: `1`; otherwise: `2`.
    group: u8,
    /// Natural sequence of digit and text tokens after any `chr` prefix.
    tokens: Vec<NaturalToken>,
    /// Original chromosome string, guaranteeing injectivity of the key.
    raw: String,
}

/// Builds a stable, human-readable chromosome sort key.
///
/// The key sorts digit-led chromosome names naturally (`2 < 10 < 23`),
/// places all digit-led names before `chr`-prefixed letter-led names, and
/// places those before unprefixed scaffolds. No lettered chromosome receives
/// a hardcoded rank: `chrM`, `chrMT`, `chrX`, and `chrY` order through their
/// natural text tokens, as do GenBank-style names and their numeric suffixes.
pub fn human_chrom_sort_key(chrom: &str) -> HumanChromSortKey {
    // Only strip a real prefix (`chr` plus at least one character); this also
    // avoids turning the bare name `chr` into an empty core, and comparing raw
    // ASCII bytes prevents a UTF-8 boundary panic on non-ASCII contig names.
    let has_chr_prefix = chrom.len() > 3 && chrom.as_bytes()[..3].eq_ignore_ascii_case(b"chr");
    let core = if has_chr_prefix { &chrom[3..] } else { chrom };
    let mut tokens = Vec::new();
    let bytes = core.as_bytes();
    let mut start = 0usize;
    while start < bytes.len() {
        let is_digit = bytes[start].is_ascii_digit();
        let end = start
            + bytes[start..]
                .iter()
                .take_while(|byte| byte.is_ascii_digit() == is_digit)
                .count();
        let raw = &core[start..end];
        if is_digit {
            let trimmed_digits = raw.trim_start_matches('0');
            tokens.push(NaturalToken::Number {
                trimmed_len: trimmed_digits.len(),
                trimmed_digits: trimmed_digits.to_string(),
                raw_len: raw.len(),
            });
        } else {
            tokens.push(NaturalToken::Text {
                lower: raw.to_lowercase(),
                raw: raw.to_string(),
            });
        }
        start = end;
    }
    HumanChromSortKey {
        // Digit-led cores form the primary human chromosome block. Keeping
        // all `chr*` letter names in their own next block preserves UCSC-style
        // contigs ahead of unprefixed GenBank scaffolds without naming any
        // specific chromosome letter.
        group: if core.as_bytes().first().is_some_and(u8::is_ascii_digit) {
            0
        } else if has_chr_prefix {
            1
        } else {
            2
        },
        tokens,
        raw: chrom.to_string(),
    }
}

/// Compares two chromosome names in human-readable natural order.
///
/// Callers use this instead of embedding chromosome-specific ranks so merge,
/// cohort, and Summary writers share one deterministic ordering contract.
pub fn compare_human_chrom(a: &str, b: &str) -> std::cmp::Ordering {
    human_chrom_sort_key(a).cmp(&human_chrom_sort_key(b))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ClipPlacement {
    pub(crate) pos: i32,
    pub(crate) clip_offset: usize,
    pub(crate) len: usize,
}

/// Smallest compressed BAM shard size worth parallelizing.
///
/// BGZF streams are block-compressed, and overly small shards make the
/// "search forward to the next block header" fallback ambiguous on tiny BAMs.
/// That can land non-zero shards inside incomplete compressed members and yield
/// decoder errors such as `failed to fill whole buffer`. Capping the shard count
/// by a conservative compressed-byte minimum keeps tiny regression BAMs stable
/// while leaving large production BAMs fully parallel.
pub const MIN_BAM_SHARD_BYTES: usize = 4 * 1024 * 1024;

/// Unified representation of one alignment record used by Scan1 and Scan2.
///
/// `Cow` keeps the type flexible: BAM/SAM parsers can borrow transient slices or
/// promote data to owned strings when groups must outlive the parser buffer.
#[derive(Debug, Clone)]
pub struct AlignmentRecord<'a> {
    pub flag: i32,
    pub chrom: Cow<'a, str>,
    pub pos: i32,
    pub mapq: i32,
    pub cigar: Cow<'a, str>,
    pub seq: Cow<'a, str>,
    /// Raw BWA `XA:Z` payload retained for post-Summary segment selection.
    ///
    /// Core CIRI3 parity logic ignores optional tags, but the segments sidecar
    /// needs mapper alternatives to avoid choosing a paralogous primary
    /// alignment when a confirmed circRNA-compatible placement is available.
    pub xa: Cow<'a, str>,
}

/// Returns the reverse complement of a DNA sequence.
///
/// This helper preserves non-ACGT characters as-is because the reference and read
/// sequences may contain `N`, and parity code expects those positions to survive.
pub fn reverse_complement(seq: &str) -> String {
    seq.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            'a' => 't',
            't' => 'a',
            'c' => 'g',
            'g' => 'c',
            _ => c,
        })
        .collect()
}

/// Parses a SAM-like CIGAR into `(length, op)` pairs for sidecar formatting.
///
/// This helper intentionally performs only lightweight syntax parsing and keeps
/// operation semantics with the caller. It is used by Scan1/Scan2 sidecar
/// writers, where pulling in segments chain reconstruction would create an
/// unnecessary dependency from the parity-sensitive scan stages.
pub fn parse_cigar_ops_basic(cigar: &str) -> Option<Vec<(i32, char)>> {
    let mut ops = Vec::new();
    let mut number = String::new();
    for ch in cigar.chars() {
        if ch.is_ascii_digit() {
            number.push(ch);
            continue;
        }
        let len = number.parse::<i32>().ok()?;
        number.clear();
        ops.push((len, ch));
    }
    if number.is_empty() {
        Some(ops)
    } else {
        None
    }
}

/// Returns whether a CIGAR is exactly `<read_len>M` without allocating.
///
/// Hot Scan2 and segments paths only need to recognize the canonical full-match
/// CIGAR used by Java-compatible FSJ logic. This helper preserves the exact
/// string-level behavior of comparing with `format!("{}M", read_len)` while
/// avoiding a temporary `String` for every alignment.
pub(crate) fn cigar_is_full_match(cigar: &str, read_len: i32) -> bool {
    let Some(digits) = cigar.strip_suffix('M') else {
        return false;
    };
    if digits.is_empty() || read_len < 0 {
        return false;
    }
    if digits.len() > 1 && digits.as_bytes()[0] == b'0' {
        return false;
    }
    let mut value = 0_i32;
    for byte in digits.bytes() {
        if !byte.is_ascii_digit() {
            return false;
        }
        value = match value
            .checked_mul(10)
            .and_then(|v| v.checked_add((byte - b'0') as i32))
        {
            Some(value) => value,
            None => return false,
        };
    }
    value == read_len
}

/// Encodes only recoverable soft-clipped bases for segment-evidence sidecars.
///
/// Storing full read sequences would inflate the BSJ sidecar substantially. The
/// final segments stage only needs clipped subsequences, so the compact
/// `L:<seq>,R:<seq>` payload keeps I/O bounded while retaining the local evidence
/// validated by Scan1/Scan2.
pub fn clip_sequence_payload(cigar: &str, seq: &str) -> String {
    if seq.is_empty() || seq == "*" || !cigar.contains('S') {
        return "*".to_string();
    }
    let Some(ops) = parse_cigar_ops_basic(cigar) else {
        return "*".to_string();
    };
    let mut fields = Vec::new();
    if let Some((len, 'S')) = ops.first().copied() {
        if let Some(part) = seq.get(..len as usize) {
            fields.push(format!("L:{}", part));
        }
    }
    if let Some((len, 'S')) = ops.last().copied() {
        if let Some(part) = seq.get(seq.len().saturating_sub(len as usize)..) {
            fields.push(format!("R:{}", part));
        }
    }
    if fields.is_empty() {
        "*".to_string()
    } else {
        fields.join(",")
    }
}

/// Builds a minimap2-compatible short-form cs payload for one mapper alignment.
///
/// This is used by Scan1/Scan2 sidecars to retain allele bases without spilling
/// full read sequences. The payload intentionally stays in standard short-form
/// cs syntax here; CIRI's custom `<...>` back-splice op is added later when the
/// post-Summary chain materializer joins selected blocks across a BSJ boundary.
pub fn alignment_short_cs(
    cigar: &str,
    seq: &str,
    chrom: &str,
    pos: i32,
    reference: &HashMap<String, String>,
) -> String {
    if seq.is_empty() || seq == "*" || pos <= 0 {
        return "*".to_string();
    }
    let Some(chr_seq) = reference.get(chrom) else {
        return "*".to_string();
    };
    let Some(ops) = parse_cigar_ops_basic(cigar) else {
        return "*".to_string();
    };
    // Pre-allocate output: the cs string is typically ~1.5x the read length
    // (matches become `:N`, each mismatch becomes `*xy`). This avoids multiple
    // String growth reallocations for long reads.
    let mut out = String::with_capacity(seq.len() * 2);
    let mut matches = 0usize;
    let mut read_idx = 0usize;
    let mut ref_pos = pos;
    // Compare bytes case-insensitively without allocating a lowercase copy of
    // the full read sequence (previously ~10 KB allocation per alignment call).
    let seq_bytes = seq.as_bytes();
    for (len, op) in ops {
        if len < 0 {
            return "*".to_string();
        }
        let len = len as usize;
        match op {
            'M' | '=' | 'X' => {
                let start = (ref_pos - 1) as usize;
                let end = start + len;
                let Some(reference_part) = chr_seq.get(start..end) else {
                    return "*".to_string();
                };
                let Some(query_part) = seq_bytes.get(read_idx..read_idx + len) else {
                    return "*".to_string();
                };
                let ref_bytes = reference_part.as_bytes();
                for (&ref_byte, &query_byte) in ref_bytes.iter().zip(query_part.iter()) {
                    let rl = ref_byte.to_ascii_lowercase();
                    let ql = query_byte.to_ascii_lowercase();
                    if rl == ql {
                        matches += 1;
                    } else {
                        flush_short_cs_match(&mut out, &mut matches);
                        out.push('*');
                        out.push(rl as char);
                        out.push(ql as char);
                    }
                }
                read_idx += len;
                ref_pos += len as i32;
            }
            'I' => {
                let Some(query_part) = seq_bytes.get(read_idx..read_idx + len) else {
                    return "*".to_string();
                };
                flush_short_cs_match(&mut out, &mut matches);
                out.push('+');
                // Push lowercase insertion bases without allocating a String.
                for &b in query_part {
                    out.push(b.to_ascii_lowercase() as char);
                }
                read_idx += len;
            }
            'D' => {
                let start = (ref_pos - 1) as usize;
                let end = start + len;
                let Some(reference_part) = chr_seq.get(start..end) else {
                    return "*".to_string();
                };
                flush_short_cs_match(&mut out, &mut matches);
                out.push('-');
                for &b in reference_part.as_bytes() {
                    out.push(b.to_ascii_lowercase() as char);
                }
                ref_pos += len as i32;
            }
            'N' => {
                flush_short_cs_match(&mut out, &mut matches);
                let donor =
                    reference_dinucleotide_lower(chr_seq, ref_pos).unwrap_or_else(|| "nn".into());
                let acceptor = reference_dinucleotide_lower(chr_seq, ref_pos + len as i32 - 2)
                    .unwrap_or_else(|| "nn".into());
                let _ = write!(&mut out, "~{}{}{}", donor, len, acceptor);
                ref_pos += len as i32;
            }
            'S' => read_idx += len,
            'H' | 'P' => {}
            _ => return "*".to_string(),
        }
    }
    flush_short_cs_match(&mut out, &mut matches);
    if out.is_empty() {
        "*".to_string()
    } else {
        out
    }
}

fn flush_short_cs_match(out: &mut String, matches: &mut usize) {
    if *matches > 0 {
        let _ = write!(out, ":{}", *matches);
        *matches = 0;
    }
}

fn reference_dinucleotide_lower(chr_seq: &str, start: i32) -> Option<String> {
    if start <= 0 {
        return None;
    }
    let start = (start - 1) as usize;
    let end = start + 2;
    chr_seq.get(start..end).map(|seq| seq.to_ascii_lowercase())
}

/// Adds pseudo-alignment rows for local clip evidence accepted with BSJ calls.
///
/// This helper is deliberately sidecar-only: Scan1/Scan2 first make their normal
/// CIRI3-compatible BSJ decision, then use the confirmed circ span to place
/// clipped subsequences inside that circ interval. Full-clip exact matches are
/// preferred; if the full clip does not place, the longest prefix/suffix partial
/// exact match is retained when it still satisfies the minimum length. The
/// resulting rows feed post-Summary segment assembly but never Summary itself.
pub fn local_clip_evidence_lines<'a>(
    read_id: &str,
    stage: &str,
    alignments: &[&AlignmentRecord<'a>],
    bsj_lines: &[String],
    reference: &HashMap<String, String>,
    min_clip_len: usize,
) -> Vec<String> {
    let mut circ_spans = Vec::new();
    let mut seen_circ = HashSet::new();
    for line in bsj_lines {
        if let Some((chr, start, end)) = parse_bsj_line_span(line) {
            if seen_circ.insert(format!("{chr}\t{start}\t{end}")) {
                circ_spans.push((chr, start, end));
            }
        }
    }
    if circ_spans.is_empty() {
        return Vec::new();
    }

    let mut rows = Vec::new();
    let mut seen_rows = HashSet::new();
    for (chr, circ_start, circ_end) in circ_spans {
        let Some(chr_seq) = reference.get(&chr) else {
            continue;
        };
        if circ_start <= 0 || circ_end < circ_start || circ_end as usize > chr_seq.len() {
            continue;
        }
        let circ_seq = chr_seq[(circ_start - 1) as usize..circ_end as usize].to_uppercase();
        for aln in alignments {
            if aln.chrom.as_ref() != chr || aln.seq.is_empty() || aln.seq.as_ref() == "*" {
                continue;
            }
            let payload = clip_sequence_payload(aln.cigar.as_ref(), aln.seq.as_ref());
            if payload == "*" {
                continue;
            }
            for (side, clip_seq) in parse_clip_payload(&payload) {
                if clip_seq.len() < min_clip_len || clip_seq.contains('N') {
                    continue;
                }
                // SAM/BAM stores the sequence for this alignment record in the
                // same orientation used by its CIGAR. Reversing clips again for
                // `0x10` records loses valid circ-side local blocks from reverse
                // strand BSJ reads.
                let genomic_query = clip_seq.to_uppercase();
                if genomic_query.contains('N') {
                    continue;
                }
                let mut candidates = clip_match_placements(
                    &circ_seq,
                    &genomic_query,
                    circ_start,
                    circ_end,
                    min_clip_len,
                );
                candidates.truncate(4);
                for placement in candidates {
                    let read_len = aln.seq.len() as i32;
                    let Some(cigar) = clip_placement_cigar(
                        side,
                        clip_seq.len(),
                        placement.clip_offset,
                        placement.len,
                        read_len,
                    ) else {
                        continue;
                    };
                    let pos = placement.pos;
                    let flag = aln.flag | 0x800;
                    let key = format!("{flag}\t{chr}\t{pos}\t{cigar}");
                    if !seen_rows.insert(key) {
                        continue;
                    }
                    let mate = if flag & 0x40 != 0 { "R1" } else { "R2" };
                    let cs = alignment_short_cs(&cigar, aln.seq.as_ref(), &chr, pos, reference);
                    rows.push(format!(
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t*\t{}\t*",
                        read_id,
                        stage,
                        mate,
                        flag,
                        chr,
                        pos,
                        aln.mapq.saturating_sub(1),
                        cigar,
                        read_len,
                        cs
                    ));
                }
            }
        }
    }
    rows
}

/// Builds a pseudo-CIGAR for one full or partial local clip placement.
///
/// `clip_offset` is zero-based inside the clipped subsequence. Left clips occupy
/// read positions starting at one; right clips occupy the terminal read suffix.
/// Preserving both surrounding soft clips lets the post-Summary chain builder
/// know where a partial local block sits within the mate read.
pub(crate) fn clip_placement_cigar(
    side: char,
    clip_len: usize,
    clip_offset: usize,
    match_len: usize,
    read_len: i32,
) -> Option<String> {
    if match_len == 0 || clip_offset + match_len > clip_len || read_len <= 0 {
        return None;
    }
    let read_len = read_len as usize;
    let read_start = match side {
        'L' => clip_offset + 1,
        'R' => read_len.checked_sub(clip_len)? + clip_offset + 1,
        _ => return None,
    };
    let read_end = read_start + match_len - 1;
    if read_end > read_len {
        return None;
    }
    Some(spliced_single_match_cigar(
        read_start - 1,
        match_len,
        read_len - read_end,
    ))
}

/// Formats one local pseudo-alignment with optional terminal soft clips.
fn spliced_single_match_cigar(leading_s: usize, match_len: usize, trailing_s: usize) -> String {
    let mut cigar = String::new();
    if leading_s > 0 {
        cigar.push_str(&format!("{leading_s}S"));
    }
    cigar.push_str(&format!("{match_len}M"));
    if trailing_s > 0 {
        cigar.push_str(&format!("{trailing_s}S"));
    }
    cigar
}

/// Extracts the circ span from old, display, or priority-annotated BSJ rows.
fn parse_bsj_line_span(line: &str) -> Option<(String, i32, i32)> {
    let parts: Vec<&str> = line.split('\t').collect();
    if parts.is_empty() {
        return None;
    }
    let payload_start = if parts.len() >= 3
        && is_bsj_mate_label(parts[1])
        && (parts[2] == "0" || parts[2] == "1")
    {
        3
    } else if parts.len() >= 2 && is_bsj_mate_label(parts[1]) {
        2
    } else {
        1
    };
    if parts.len() < payload_start + 5 {
        return None;
    }
    let chr = parts[payload_start + 2].to_string();
    let start = parts[payload_start + 3].parse::<i32>().ok()?;
    let end = parts[payload_start + 4].parse::<i32>().ok()?;
    Some((chr, start, end))
}

/// Parses compact sidecar clip payload fields.
pub(crate) fn parse_clip_payload(payload: &str) -> Vec<(char, &str)> {
    payload
        .split(',')
        .filter_map(|field| {
            let (side, seq) = field.split_once(':')?;
            let side = side.chars().next()?;
            matches!(side, 'L' | 'R').then_some((side, seq))
        })
        .collect()
}

/// Finds full or longest prefix/suffix partial clip placements.
pub(crate) fn clip_match_placements(
    circ_seq: &str,
    genomic_query: &str,
    circ_start: i32,
    circ_end: i32,
    min_clip_len: usize,
) -> Vec<ClipPlacement> {
    let query_len = genomic_query.len();
    let full: Vec<ClipPlacement> =
        exact_clip_match_positions(circ_seq, genomic_query, circ_start, circ_end)
            .into_iter()
            .map(|pos| ClipPlacement {
                pos,
                clip_offset: 0,
                len: query_len,
            })
            .collect();
    if !full.is_empty() {
        return full;
    }
    if query_len <= min_clip_len {
        return Vec::new();
    }

    for len in (min_clip_len..query_len).rev() {
        let mut placements = Vec::new();
        let mut seen = HashSet::new();
        for clip_offset in [0, query_len - len] {
            if !seen.insert(clip_offset) {
                continue;
            }
            let sub_query = &genomic_query[clip_offset..clip_offset + len];
            placements.extend(
                exact_clip_match_positions(circ_seq, sub_query, circ_start, circ_end)
                    .into_iter()
                    .map(|pos| ClipPlacement {
                        pos,
                        clip_offset,
                        len,
                    }),
            );
        }
        if !placements.is_empty() {
            placements.sort_by_key(|placement| {
                let end = placement.pos + placement.len as i32 - 1;
                (
                    (placement.pos - circ_start)
                        .abs()
                        .min((end - circ_end).abs()),
                    placement.pos,
                    placement.clip_offset,
                )
            });
            return placements;
        }
    }
    Vec::new()
}

/// Finds exact local-clip placements and ranks boundary-near hits first.
pub(crate) fn exact_clip_match_positions(
    circ_seq: &str,
    genomic_query: &str,
    circ_start: i32,
    circ_end: i32,
) -> Vec<i32> {
    let mut positions = Vec::new();
    let mut offset = 0usize;
    while let Some(found) = circ_seq[offset..].find(genomic_query) {
        let absolute = offset + found;
        let pos = circ_start + absolute as i32;
        positions.push(pos);
        offset = absolute + 1;
    }
    let len = genomic_query.len() as i32;
    positions.sort_by_key(|pos| {
        let end = *pos + len - 1;
        ((*pos - circ_start).abs().min((end - circ_end).abs()), *pos)
    });
    positions
}

/// Parses memory strings like `2G`, `512M`, or `1024K` into bytes.
///
/// The fallback defaults intentionally match the historical CLI behavior rather
/// than failing hard on malformed input.
pub fn parse_mem_str(mem_str: &str) -> u64 {
    let s = mem_str.to_uppercase();
    if s.ends_with('G') {
        s[..s.len() - 1].parse::<u64>().unwrap_or(2) * 1024 * 1024 * 1024
    } else if s.ends_with('M') {
        s[..s.len() - 1].parse::<u64>().unwrap_or(2048) * 1024 * 1024
    } else if s.ends_with('K') {
        s[..s.len() - 1].parse::<u64>().unwrap_or(2097152) * 1024
    } else {
        s.parse::<u64>().unwrap_or(2) * 1024 * 1024 * 1024 // Default 2G
    }
}

/// Returns the final Summary output path for one CLI `-o/--out` prefix.
///
/// The CLI now treats `-o` strictly as a prefix so all outputs follow one
/// predictable scheme. Stage-local files such as `.bsj1/.bsj2` are now
/// implementation details that the CLI removes unless `--debug` is set.
///
/// Keeping the naming centralized here avoids another round of drift between
/// CLI help, logging, temporary-file cleanup, and test fixtures.
pub fn result_path_for_output(output_arg: &str) -> String {
    format!("{}.out", output_arg)
}

/// Returns the sidecar log path for one CLI prefix.
///
/// This file stores the high-level stage summaries emitted by the main pipeline
/// so long runs can be reviewed after the terminal session ends.
pub fn log_path_for_output(output_arg: &str) -> String {
    format!("{}.log", output_arg)
}

/// Returns the targeted read-trace path for one CLI prefix.
///
/// `--trace` writes verbose per-read processing traces here so they do not get
/// mixed into the always-on stage summary log.
pub fn trace_path_for_output(output_arg: &str) -> String {
    format!("{}.trace.log", output_arg)
}

/// Returns the profiling report path for one CLI prefix.
///
/// `--perf` is intentionally a boolean switch, so profiling output always lands
/// in a predictable sibling file without forcing the user to invent another
/// path on the command line.
pub fn perf_path_for_output(output_arg: &str) -> String {
    format!("{}.perf.log", output_arg)
}

/// Returns the merged Scan1 BSJ output path for one CLI prefix.
pub fn bsj1_path_for_output(output_arg: &str) -> String {
    format!("{}.bsj1", output_arg)
}

/// Returns the Scan1 segments-evidence sidecar path for one CLI prefix.
///
/// This file is intentionally separate from `.bsj1`: Summary consumes `.bsj1`
/// for CIRI3 parity, while the segments sidecar keeps read-level alignment
/// blocks for post-Summary internal-structure reconstruction.
pub fn segments1_path_for_output(output_arg: &str) -> String {
    format!("{}.segments1", output_arg)
}

/// Returns the final combined BSJ output path for one CLI prefix.
pub fn bsj_path_for_output(output_arg: &str) -> String {
    format!("{}.bsj", output_arg)
}

/// Returns whether a field is the mate label used by the expanded BSJ protocol.
///
/// The parser helpers below deliberately accept both the historical CIRI3-style
/// BSJ rows and the new mate-level rows. That compatibility keeps `Summary` and
/// `Scan2` focused on their parity logic instead of scattering column-offset
/// checks across hot code paths.
pub fn is_bsj_mate_label(value: &str) -> bool {
    value == "R1" || value == "R2"
}

/// Returns the first field index of the legacy BSJ payload.
///
/// Old rows start with `read_id, cigar, tag...`; new rows start with
/// `read_id, mate_label, priority, cigar, tag...`.
pub fn bsj_payload_start(parts: &[&str]) -> usize {
    if parts.len() >= 3 && is_bsj_mate_label(parts[1]) && (parts[2] == "0" || parts[2] == "1") {
        3
    } else {
        1
    }
}

/// Returns whether a BSJ row should participate in the Java-compatible summary.
///
/// Historical rows have no explicit priority and are therefore treated as
/// summary-priority rows. New mate-level rows must use `priority=1`.
pub fn bsj_is_summary_priority(parts: &[&str]) -> bool {
    let payload_start = bsj_payload_start(parts);
    payload_start == 1 || parts.get(2).is_some_and(|priority| *priority == "1")
}

/// Returns the basename used for Scan2 shard-local BSJ spill files.
pub fn bsj2_path_for_output(output_arg: &str) -> String {
    format!("{}.bsj2", output_arg)
}

/// Returns the Scan2 segments-evidence sidecar path for one CLI prefix.
///
/// This mirrors [`segments1_path_for_output`] for Scan2 rescue reads and lets
/// the final `<prefix>.segments` stage avoid re-scanning BAM/SAM for confirmed
/// BSJ read-level blocks.
pub fn segments2_path_for_output(output_arg: &str) -> String {
    format!("{}.segments2", output_arg)
}

/// Returns the Scan2 non-BSJ segments sidecar path for one CLI prefix.
///
/// Unlike `.segments1/2`, this file is not restricted to confirmed BSJ reads.
/// Scan2 writes read-level backward/outward topology candidates here so the
/// post-Summary segments stage can avoid a third full BAM scan while still
/// allowing candidates with no known circRNA or BSJ assignment.
pub fn segments_non_bsj_path_for_output(output_arg: &str) -> String {
    format!("{}.segments.non_bsj", output_arg)
}

/// Returns the basename used for FSJ shard-local spill files.
///
/// The pipeline no longer keeps a final `.fsj` artifact, but the `<prefix>.fsj`
/// stem is still used to name temporary spill files such as
/// `<prefix>.fsj.part_0001.tmp`.
pub fn fsj_path_for_output(output_arg: &str) -> String {
    format!("{}.fsj", output_arg)
}

/// Returns the temporary spill-file path for one shard-local intermediate.
///
/// Stable zero-padded numbering keeps shard files easy to scan by eye and
/// avoids mixing two historical naming schemes (`.shard_N` vs `fsj_shard_N`).
/// The input must be the logical merged artifact name or stem without a
/// pre-existing `.tmp` suffix; shard files are always named
/// `<merged>.part_XXXX.tmp` so every parallel stage uses the same convention.
pub fn part_path(final_path: &str, part_idx: usize) -> String {
    format!("{}.part_{:04}.tmp", final_path, part_idx + 1)
}

/// Chooses a safe BAM shard count for BGZF-parallel Scan1/Scan2 processing.
///
/// Policy (user-approved 2026-11-23):
/// - Small BAMs (`len <= threads x 64 MiB`): one shard per thread, so all
///   workers stay busy on modest inputs.
/// - Large BAMs: fixed 64 MiB shards. Shard sizing benchmark (2026-11-22,
///   19 GiB BAM with circ reads clustered in the file head): 16/32/64 MiB
///   shards all finished in 727-731s (dense-region imbalance is amortized by
///   rayon work-stealing and the absolute time difference is negligible),
///   while 4 MiB shards cost +7% in part-file merge fragmentation.
/// - Floor: shard count never exceeds `len / 4 MiB` (no fragment shards).
/// - Cap: 8192 shards bounds merge overhead on extreme sizes.
///
/// `CIRI_SHARD_BYTES` overrides the sizing with fixed per-shard bytes
/// (tuning/testing knob).
pub fn bam_shard_count(file_len: usize, requested_threads: usize) -> usize {
    // Tuning/test override: fixed per-shard bytes wins over the thread-derived
    // count (e.g. CIRI_SHARD_BYTES=16777216 forces 16 MiB shards; set to
    // file_len/16 to reproduce a 16-shard baseline for shard-sizing runs).
    if let Ok(bytes) = std::env::var("CIRI_SHARD_BYTES") {
        if let Ok(bytes) = bytes.parse::<usize>() {
            if bytes > 0 {
                return file_len.div_ceil(bytes).clamp(1, 8192);
            }
        }
    }
    let threads = requested_threads.max(1);
    let by_threads = threads;
    let by_64m = file_len.div_ceil(64 * 1024 * 1024);
    let shards = by_threads.max(by_64m);
    let by_floor = (file_len / MIN_BAM_SHARD_BYTES).max(1);
    shards.min(by_floor).clamp(1, 8192)
}

/// Monotonic counter ensuring sibling staging paths never collide within one
/// process even when multiple writers stage files concurrently.
static STAGED_PATH_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Strips trailing path separators while keeping the path semantics intact so
/// sibling temp names always live beside `path` rather than inside it.
fn normalize_target_path(path: &Path) -> PathBuf {
    let normalized: PathBuf = path.components().collect();
    if normalized.as_os_str().is_empty() {
        path.to_path_buf()
    } else {
        normalized
    }
}

/// Constructs a unique sibling path `<final_path>.<tag>.<pid>.<seq>` in the
/// same directory as `final_path` so `fs::rename` stays on the same filesystem.
fn next_sibling_path(final_path: &Path, tag: &str) -> PathBuf {
    let seq = STAGED_PATH_COUNTER.fetch_add(1, Ordering::Relaxed);
    let mut os: OsString = final_path.as_os_str().to_os_string();
    os.push(format!(".{tag}.{}.{seq}", std::process::id()));
    PathBuf::from(os)
}

/// Removes a file, symlink, or directory tree at `path`, ignoring `NotFound`.
fn remove_path_any(path: &Path) -> io::Result<()> {
    match fs::symlink_metadata(path) {
        Ok(meta) if meta.is_dir() => fs::remove_dir_all(path),
        Ok(_) => fs::remove_file(path),
        Err(err) if err.kind() == io::ErrorKind::NotFound => Ok(()),
        Err(err) => Err(err),
    }
}

/// Closed staged output file awaiting atomic publication onto `final_path`.
///
/// Holding a `StagedPath` instead of an open `File` keeps file descriptors
/// bounded while letting multi-file producers (`ciri-assemble`, `ciri --continue`)
/// finish writing every artifact before publishing any of them. Dropping an
/// uncommitted `StagedPath` deletes `temp_path` and leaves any pre-existing
/// file at `final_path` intact.
#[derive(Debug)]
pub struct StagedPath {
    temp_path: PathBuf,
    final_path: PathBuf,
    committed: bool,
}

impl StagedPath {
    /// Reserves a unique sibling temp path for an external tool (such as
    /// `samtools view` or `samtools index`) without pre-creating the file.
    ///
    /// Leaving the temp path uncreated is required because tools like
    /// `samtools index <in.bam> <out.bai>` treat an existing second positional
    /// argument as a second input BAM and fail unless `-M` is given. Dropping
    /// an uncommitted guard still removes any file created at `temp_path`.
    pub fn for_external_output(final_path: impl AsRef<Path>) -> Self {
        let final_path = normalize_target_path(final_path.as_ref());
        let temp_path = loop {
            let candidate = next_sibling_path(&final_path, "tmp");
            if fs::symlink_metadata(&candidate).is_err() {
                break candidate;
            }
        };
        Self {
            temp_path,
            final_path,
            committed: false,
        }
    }

    /// Returns the sibling staging path to pass to writers or child processes.
    pub fn temp_path(&self) -> &Path {
        &self.temp_path
    }

    /// Atomically publishes the staged file to `final_path` via POSIX `rename`.
    pub fn commit(mut self) -> Result<()> {
        fs::rename(&self.temp_path, &self.final_path).with_context(|| {
            format!(
                "failed to publish staged output {} -> {}",
                self.temp_path.display(),
                self.final_path.display()
            )
        })?;
        self.committed = true;
        Ok(())
    }
}

impl Drop for StagedPath {
    fn drop(&mut self) {
        if !self.committed {
            let _ = fs::remove_file(&self.temp_path);
        }
    }
}

/// Buffered writer backed by a sibling temporary file that publishes onto
/// `final_path` only on explicit commit.
///
/// Writing to a sibling `<final_path>.tmp.<pid>.<seq>` guarantees same-mount
/// `rename()` semantics and ensures a mid-run crash, disk-full error, or
/// validation abort never leaves a truncated file at `final_path` or clobbers
/// the previous completed run's output.
///
/// Field drop order matters: `writer` is declared before `staged`, so Rust
/// closes the OS file handle before `StagedPath::drop` unlinks `temp_path`.
pub struct StagedOutputFile {
    writer: Option<BufWriter<File>>,
    staged: Option<StagedPath>,
}

impl StagedOutputFile {
    /// Creates a new sibling temporary file with a `capacity`-byte `BufWriter`.
    ///
    /// Uses `create_new(true)` so a recycled PID can never overwrite an
    /// unrelated file; retries with the next counter value on `AlreadyExists`.
    pub fn create(final_path: impl AsRef<Path>, capacity: usize) -> Result<Self> {
        let final_path = normalize_target_path(final_path.as_ref());
        loop {
            let temp_path = next_sibling_path(&final_path, "tmp");
            match OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&temp_path)
            {
                Ok(file) => {
                    return Ok(Self {
                        writer: Some(BufWriter::with_capacity(capacity, file)),
                        staged: Some(StagedPath {
                            temp_path,
                            final_path,
                            committed: false,
                        }),
                    });
                }
                Err(err) if err.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(err) => {
                    return Err(err).with_context(|| {
                        format!(
                            "failed to create staged output file {} for {}",
                            temp_path.display(),
                            final_path.display()
                        )
                    });
                }
            }
        }
    }

    /// Flushes and closes the file handle, returning a [`StagedPath`] guard so
    /// the caller can commit multiple outputs together after every artifact is
    /// complete.
    pub fn finish_staged(mut self) -> Result<StagedPath> {
        if let Some(mut writer) = self.writer.take() {
            writer.flush()?;
            drop(writer);
        }
        Ok(self
            .staged
            .take()
            .expect("StagedOutputFile::finish_staged called once"))
    }

    /// Flushes, closes, and immediately publishes the staged file to its final
    /// destination.
    pub fn commit(self) -> Result<()> {
        self.finish_staged()?.commit()
    }
}

impl Write for StagedOutputFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.writer
            .as_mut()
            .expect("StagedOutputFile writer available")
            .write(buf)
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        self.writer
            .as_mut()
            .expect("StagedOutputFile writer available")
            .write_all(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.writer
            .as_mut()
            .expect("StagedOutputFile writer available")
            .flush()
    }
}

/// Sibling temporary directory for directory-shaped outputs such as
/// `<prefix>.matrix.zarr`.
///
/// All files inside the store are written under [`Self::temp_path`]. On
/// [`Self::commit`], a fresh destination is published via a single POSIX
/// `rename`; an existing destination is swapped through a sibling backup
/// directory with automatic rollback if the second `rename` fails, then the
/// replaced backup is deleted. Dropping an uncommitted `StagedOutputDir`
/// removes the entire temporary tree and leaves any existing store untouched.
#[derive(Debug)]
pub struct StagedOutputDir {
    temp_path: PathBuf,
    final_path: PathBuf,
    committed: bool,
}

impl StagedOutputDir {
    /// Creates a brand-new sibling temporary directory next to `final_path`.
    pub fn create(final_path: impl AsRef<Path>) -> Result<Self> {
        let final_path = normalize_target_path(final_path.as_ref());
        if let Some(parent) = final_path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).with_context(|| {
                    format!(
                        "failed to create parent directory {} for {}",
                        parent.display(),
                        final_path.display()
                    )
                })?;
            }
        }
        loop {
            let temp_path = next_sibling_path(&final_path, "tmp");
            match fs::create_dir(&temp_path) {
                Ok(()) => {
                    return Ok(Self {
                        temp_path,
                        final_path,
                        committed: false,
                    });
                }
                Err(err) if err.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(err) => {
                    return Err(err).with_context(|| {
                        format!(
                            "failed to create staged output directory {} for {}",
                            temp_path.display(),
                            final_path.display()
                        )
                    });
                }
            }
        }
    }

    /// Returns the temporary staging root where all store files should be
    /// written prior to [`Self::commit`].
    pub fn temp_path(&self) -> &Path {
        &self.temp_path
    }

    /// Publishes the staged directory at `final_path`.
    pub fn commit(mut self) -> Result<()> {
        match fs::symlink_metadata(&self.final_path) {
            Err(err) if err.kind() == io::ErrorKind::NotFound => {
                fs::rename(&self.temp_path, &self.final_path).with_context(|| {
                    format!(
                        "failed to publish staged directory {} -> {}",
                        self.temp_path.display(),
                        self.final_path.display()
                    )
                })?;
                self.committed = true;
                Ok(())
            }
            Ok(_) => {
                // POSIX `rename` cannot replace a non-empty directory in one
                // syscall, so move the old target aside first, swap the new
                // directory in (rolling back on error), and only then delete
                // the replaced backup.
                let backup_path = loop {
                    let candidate = next_sibling_path(&self.final_path, "old");
                    match fs::symlink_metadata(&candidate) {
                        Err(err) if err.kind() == io::ErrorKind::NotFound => break candidate,
                        Ok(_) => continue,
                        Err(err) => {
                            return Err(err).with_context(|| {
                                format!(
                                    "failed to check backup path {} while publishing {}",
                                    candidate.display(),
                                    self.final_path.display()
                                )
                            });
                        }
                    }
                };
                fs::rename(&self.final_path, &backup_path).with_context(|| {
                    format!(
                        "failed to move previous output {} aside to {}",
                        self.final_path.display(),
                        backup_path.display()
                    )
                })?;
                if let Err(err) = fs::rename(&self.temp_path, &self.final_path) {
                    let _ = fs::rename(&backup_path, &self.final_path);
                    return Err(err).with_context(|| {
                        format!(
                            "failed to publish staged directory {} -> {} (previous output restored)",
                            self.temp_path.display(),
                            self.final_path.display()
                        )
                    });
                }
                self.committed = true;
                // New store is already live at `final_path`; clean up the
                // replaced backup on a best-effort basis so a cleanup hiccup
                // does not falsely report the completed run as failed.
                let _ = remove_path_any(&backup_path);
                Ok(())
            }
            Err(err) => Err(err).with_context(|| {
                format!(
                    "failed to inspect destination {} before publishing staged directory",
                    self.final_path.display()
                )
            }),
        }
    }
}

impl Drop for StagedOutputDir {
    fn drop(&mut self) {
        if !self.committed {
            let _ = fs::remove_dir_all(&self.temp_path);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cmp::Ordering;

    /// Checks that one sequence of chromosome names is already sorted under
    /// the shared comparator. Sequence-based assertions make transitivity and
    /// adjacent ordering visible together.
    fn assert_sorted(names: &[&str]) {
        let mut actual: Vec<&str> = names.to_vec();
        actual.sort_by(|a, b| compare_human_chrom(a, b));
        assert_eq!(&actual, names);
    }

    #[test]
    fn chromosome_numbers_sort_naturally_with_and_without_chr() {
        let bare = (1..=11).map(|n| n.to_string()).collect::<Vec<_>>();
        let bare_refs = bare.iter().map(String::as_str).collect::<Vec<_>>();
        assert_sorted(&bare_refs);

        let prefixed = bare.iter().map(|n| format!("chr{n}")).collect::<Vec<_>>();
        let prefixed_refs = prefixed.iter().map(String::as_str).collect::<Vec<_>>();
        assert_sorted(&prefixed_refs);
    }

    #[test]
    fn digit_led_chromosomes_come_before_lettered_names() {
        assert_sorted(&["1", "2L", "2R", "10", "23", "25", "chrX", "MT", "X"]);
        assert_eq!(compare_human_chrom("23", "X"), Ordering::Less);
        assert_eq!(compare_human_chrom("25", "MT"), Ordering::Less);
        assert_eq!(compare_human_chrom("1", "chrX"), Ordering::Less);
    }

    #[test]
    fn lettered_chromosomes_use_natural_text_not_hardcoded_ranks() {
        assert_sorted(&["chrM", "chrMT", "chrUn_1", "chrX", "chrY"]);
        assert_sorted(&["M", "MT", "X", "Y"]);
        assert_eq!(compare_human_chrom("chrY", "chrM"), Ordering::Greater);
    }

    #[test]
    fn contig_number_suffixes_sort_naturally() {
        assert_eq!(
            compare_human_chrom("GL000009.2", "GL000009.10"),
            Ordering::Less
        );
        assert_eq!(
            compare_human_chrom("scaffold_2", "scaffold_10"),
            Ordering::Less
        );
    }

    #[test]
    fn chromosome_keys_have_zero_collisions() {
        let left = human_chrom_sort_key("23");
        let right = human_chrom_sort_key("X");
        assert_ne!(left, right);
        assert_ne!(human_chrom_sort_key("25"), human_chrom_sort_key("MT"));
        assert_ne!(human_chrom_sort_key("chrM"), human_chrom_sort_key("chrMT"));
        assert_ne!(human_chrom_sort_key("chr1"), human_chrom_sort_key("1"));
        assert_ne!(human_chrom_sort_key("chr01"), human_chrom_sort_key("chr1"));
    }

    #[test]
    fn test_reverse_complement() {
        assert_eq!(reverse_complement("ATGC"), "GCAT");
        assert_eq!(reverse_complement("AAttGGcc"), "ggCCaaTT");
        assert_eq!(reverse_complement("N"), "N");
    }

    #[test]
    fn test_parse_mem_str() {
        assert_eq!(parse_mem_str("1G"), 1024 * 1024 * 1024);
        assert_eq!(parse_mem_str("512M"), 512 * 1024 * 1024);
        assert_eq!(parse_mem_str("2"), 2 * 1024 * 1024 * 1024);
    }

    #[test]
    fn test_bam_shard_count() {
        assert_eq!(bam_shard_count(32 * 1024, 16), 1);
        // Small BAMs: one shard per thread (floor keeps shards >= 4 MiB).
        assert_eq!(bam_shard_count(4 * 1024 * 1024, 16), 1);
        assert_eq!(bam_shard_count(8 * 1024 * 1024, 16), 2);
        assert_eq!(bam_shard_count(128 * 1024 * 1024, 4), 4);
        assert_eq!(bam_shard_count(518 * 1024 * 1024, 16), 16);
        // Large BAMs: fixed 64 MiB shards.
        // 19 GiB / 64 MiB = 304 shards.
        assert_eq!(bam_shard_count(19 * 1024 * 1024 * 1024, 16), 304);
        assert_eq!(bam_shard_count(8 * 1024 * 1024 * 1024, 4), 128);
    }

    #[test]
    fn cigar_full_match_check_matches_canonical_string_compare() {
        assert!(cigar_is_full_match("150M", 150));
        assert!(cigar_is_full_match("0M", 0));
        assert!(!cigar_is_full_match("149M", 150));
        assert!(!cigar_is_full_match("150M1S", 150));
        assert!(!cigar_is_full_match("0150M", 150));
        assert!(!cigar_is_full_match("*", 150));
    }

    #[test]
    fn reverse_strand_clip_matches_record_sequence_orientation() {
        let mut chr = vec![b'N'; 300];
        chr[179..195].copy_from_slice(b"TTTTCTAACCTTGTGA");
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let seq = format!("{}{}", "TTTTCTAACCTTGTGA", "A".repeat(134));
        let alignment = AlignmentRecord {
            flag: 0x40 | 0x10,
            chrom: Cow::Borrowed("chr1"),
            pos: 100,
            mapq: 60,
            cigar: Cow::Borrowed("16S134M"),
            seq: Cow::Owned(seq),
            xa: Cow::Borrowed(""),
        };
        let bsj_lines = vec!["read1\tx\ty\tchr1\t100\t199".to_string()];

        let rows = local_clip_evidence_lines(
            "read1",
            "scan1_local",
            &[&alignment],
            &bsj_lines,
            &reference,
            10,
        );

        assert_eq!(
            rows,
            vec!["read1\tscan1_local\tR1\t2128\tchr1\t180\t59\t16M134S\t150\t*\t:16\t*"]
        );
    }

    #[test]
    fn local_clip_records_longest_prefix_partial_match() {
        let mut chr = vec![b'N'; 300];
        chr[179..194].copy_from_slice(b"AGCCATCTGTGAGGG");
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let seq = format!("{}{}", "AGCCATCTGTGAGGGA", "A".repeat(134));
        let alignment = AlignmentRecord {
            flag: 0x40,
            chrom: Cow::Borrowed("chr1"),
            pos: 195,
            mapq: 60,
            cigar: Cow::Borrowed("16S134M"),
            seq: Cow::Owned(seq),
            xa: Cow::Borrowed(""),
        };
        let bsj_lines = vec!["read1\tx\ty\tchr1\t100\t250".to_string()];

        let rows = local_clip_evidence_lines(
            "read1",
            "scan1_local",
            &[&alignment],
            &bsj_lines,
            &reference,
            10,
        );

        assert_eq!(
            rows,
            vec!["read1\tscan1_local\tR1\t2112\tchr1\t180\t59\t15M135S\t150\t*\t:15\t*"]
        );
    }

    #[test]
    fn local_clip_records_longest_suffix_partial_match() {
        let mut chr = vec![b'N'; 300];
        chr[199..214].copy_from_slice(b"CACATGTGGACTAAA");
        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), String::from_utf8(chr).unwrap());
        let seq = format!("{}{}", "TTTTTTTTTTTTCACATGTGGACTAAA", "A".repeat(123));
        let alignment = AlignmentRecord {
            flag: 0x80,
            chrom: Cow::Borrowed("chr1"),
            pos: 215,
            mapq: 60,
            cigar: Cow::Borrowed("27S123M"),
            seq: Cow::Owned(seq),
            xa: Cow::Borrowed(""),
        };
        let bsj_lines = vec!["read1\tx\ty\tchr1\t100\t250".to_string()];

        let rows = local_clip_evidence_lines(
            "read1",
            "scan1_local",
            &[&alignment],
            &bsj_lines,
            &reference,
            10,
        );

        assert_eq!(
            rows,
            vec!["read1\tscan1_local\tR2\t2176\tchr1\t200\t59\t12S15M123S\t150\t*\t:15\t*"]
        );
    }

    #[test]
    fn test_output_paths_for_prefix() {
        assert_eq!(result_path_for_output("sample.ciri"), "sample.ciri.out");
        assert_eq!(log_path_for_output("sample.ciri"), "sample.ciri.log");
        assert_eq!(bsj1_path_for_output("sample.ciri"), "sample.ciri.bsj1");
        assert_eq!(bsj_path_for_output("sample.ciri"), "sample.ciri.bsj");
        assert_eq!(bsj2_path_for_output("sample.ciri"), "sample.ciri.bsj2");
        assert_eq!(fsj_path_for_output("sample.ciri"), "sample.ciri.fsj");
        assert_eq!(
            part_path("sample.ciri.bsj", 0),
            "sample.ciri.bsj.part_0001.tmp"
        );
        assert_eq!(
            part_path("sample.ciri.segments", 15),
            "sample.ciri.segments.part_0016.tmp"
        );
    }

    #[test]
    fn staged_output_file_commits_and_preserves_existing_on_drop() {
        let dir = tempfile::tempdir().unwrap();
        let target = dir.path().join("out.tsv");
        fs::write(&target, "previous-complete\n").unwrap();

        // Uncommitted write leaves the existing file intact and deletes the temp.
        {
            let mut staged = StagedOutputFile::create(&target, 1024).unwrap();
            staged.write_all(b"partial-aborted").unwrap();
            staged.flush().unwrap();
        }
        assert_eq!(fs::read_to_string(&target).unwrap(), "previous-complete\n");
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);

        // Dropping a closed StagedPath also cleans up and preserves the target.
        {
            let mut staged = StagedOutputFile::create(&target, 1024).unwrap();
            staged.write_all(b"closed-but-uncommitted").unwrap();
            let _guard = staged.finish_staged().unwrap();
        }
        assert_eq!(fs::read_to_string(&target).unwrap(), "previous-complete\n");
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);

        // Committing replaces the target atomically and leaves no temp file.
        let mut staged = StagedOutputFile::create(&target, 1024).unwrap();
        staged.write_all(b"new-complete\n").unwrap();
        staged.commit().unwrap();
        assert_eq!(fs::read_to_string(&target).unwrap(), "new-complete\n");
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    #[test]
    fn staged_output_dir_swaps_existing_and_preserves_on_drop() {
        let dir = tempfile::tempdir().unwrap();
        let store = dir.path().join("merged.matrix.zarr");

        // Fresh publish creates the directory atomically.
        let staged_first = StagedOutputDir::create(&store).unwrap();
        fs::write(staged_first.temp_path().join("old_only.txt"), "v1").unwrap();
        fs::write(staged_first.temp_path().join("shared.txt"), "v1").unwrap();
        staged_first.commit().unwrap();
        assert_eq!(fs::read_to_string(store.join("shared.txt")).unwrap(), "v1");
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);

        // Uncommitted rerun leaves the v1 directory untouched and deletes staging.
        {
            let staged_aborted = StagedOutputDir::create(&store).unwrap();
            fs::write(staged_aborted.temp_path().join("shared.txt"), "corrupt").unwrap();
        }
        assert_eq!(fs::read_to_string(store.join("shared.txt")).unwrap(), "v1");
        assert!(store.join("old_only.txt").exists());
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);

        // Committed rerun swaps in v2, removes stale files from v1, and leaves no backup dir.
        let staged_second = StagedOutputDir::create(&store).unwrap();
        fs::write(staged_second.temp_path().join("shared.txt"), "v2").unwrap();
        staged_second.commit().unwrap();
        assert_eq!(fs::read_to_string(store.join("shared.txt")).unwrap(), "v2");
        assert!(!store.join("old_only.txt").exists());
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    #[test]
    fn staged_external_path_commits_and_cleans_up_on_drop() {
        let dir = tempfile::tempdir().unwrap();
        let target = dir.path().join("sample.segments.bam");
        fs::write(&target, "previous-bam").unwrap();

        // Uncommitted external output is removed on drop and preserves target.
        {
            let staged = StagedPath::for_external_output(&target);
            assert!(
                !staged.temp_path().exists(),
                "external staged path must start uncreated for tools like samtools index"
            );
            fs::write(staged.temp_path(), "partial-bam").unwrap();
        }
        assert_eq!(fs::read_to_string(&target).unwrap(), "previous-bam");
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);

        // Committed external output replaces target atomically with zero temps left.
        let staged = StagedPath::for_external_output(&target);
        fs::write(staged.temp_path(), "new-bam").unwrap();
        staged.commit().unwrap();
        assert_eq!(fs::read_to_string(&target).unwrap(), "new-bam");
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 1);
    }
}
