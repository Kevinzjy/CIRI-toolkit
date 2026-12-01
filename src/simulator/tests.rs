use pretty_assertions::assert_eq;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use super::{
    format_segments, is_outward_facing_truth, run, sample_circular_insert_len, sample_insert_len,
    select_fastq_compressor_from_availability, FastqCompressor, Lcg64, SimulateArgs, SourceBase,
};

const ISOFORM_HEADER: &str = "circ_id\tchrom\tstart\tend\tstrand\tgene_id\ttranscript_id\tcoverage\tread_cnt\tbsj_read_cnt\tisoform_cnt\tisoform_exons\tisoform_len\tisoform_read_cnt\tisoform_bsj_read_cnt";
const READS_HEADER: &str = "read_id\tcirc_id\tchrom\tstart\tend\tstrand\tisoform_id\tis_circular\tis_bsj\tr1_segments\tr1_is_bsj\tr2_segments\tr2_is_bsj\ttype";
const USAGE_HEADER: &str =
    "circ_id\tchrom\tstart\tend\tstrand\tisoform_id\tusage\tread_cnt\tbsj_read_cnt";

fn base_args() -> SimulateArgs {
    SimulateArgs {
        threads: 0,
        ref_fasta: "unused.fa".to_string(),
        gtf: "unused.gtf".to_string(),
        out_prefixes: vec!["unused".to_string()],
        chrom: None,
        circ_count: 1,
        switching_event: 0,
        circ_coverage: 10.0,
        linear_coverage: 0.1,
        scale: 0.5,
        read_len: 150,
        insert_len: 260,
        insert_sd: 40.0,
        insert_len_minor: 420,
        insert_sd_minor: 60.0,
        minor_insert_fraction: 0.10,
        error_rate: 0.002,
        exon_exclusive_rate: 0.25,
        ciri_long: None,
        allow_novel_loci: false,
        multi_isoform_ratio: 0.0,
        max_isoforms: 4,
        major_usage_min: 0.0,
        major_usage_max: 0.0,
        total_size: None,
        bsj_fraction: None,
        no_shuffle: false,
        seed: 5,
    }
}

#[test]
fn selects_gzip_when_pigz_is_unavailable() {
    assert_eq!(
        select_fastq_compressor_from_availability(false, true).unwrap(),
        FastqCompressor::Gzip
    );
}

#[test]
fn fails_when_no_fastq_compressor_exists() {
    let err = select_fastq_compressor_from_availability(false, false).unwrap_err();
    assert!(err.to_string().contains("neither pigz nor gzip"));
}

#[test]
fn short_circ_sampling_biases_insert_toward_circ_length() {
    let args = base_args();
    let mut circ_rng = Lcg64::new(7);
    let mut generic_rng = Lcg64::new(7);
    let short_circ_len = 220usize;
    let samples = 2048usize;

    let circ_mean = (0..samples)
        .map(|_| sample_circular_insert_len(short_circ_len, &args, &mut circ_rng) as f64)
        .sum::<f64>()
        / samples as f64;
    let generic_mean = (0..samples)
        .map(|_| sample_insert_len(&args, &mut generic_rng) as f64)
        .sum::<f64>()
        / samples as f64;

    assert!(
        circ_mean < generic_mean - 20.0,
        "short circ insert mean should shift below generic PE mixture: circ_mean={circ_mean}, generic_mean={generic_mean}"
    );
    assert!(
        (circ_mean - short_circ_len as f64).abs() < 30.0,
        "short circ insert mean should stay close to circ length: circ_mean={circ_mean}, circ_len={short_circ_len}"
    );
}

#[test]
fn simulator_segments_keep_read_chain_bsj_order() {
    let source_map = vec![
        SourceBase {
            coord: 100,
            exon_idx: 0,
        },
        SourceBase {
            coord: 101,
            exon_idx: 0,
        },
        SourceBase {
            coord: 200,
            exon_idx: 1,
        },
        SourceBase {
            coord: 201,
            exon_idx: 1,
        },
    ];

    let plus = format_segments(&source_map, '+', 2, 3, true);
    assert_eq!(plus.text, "200-201:+|<bsj>|100-100:+");
    assert!(plus.is_bsj);

    let minus_source_map = vec![
        SourceBase {
            coord: 201,
            exon_idx: 1,
        },
        SourceBase {
            coord: 200,
            exon_idx: 1,
        },
        SourceBase {
            coord: 101,
            exon_idx: 0,
        },
        SourceBase {
            coord: 100,
            exon_idx: 0,
        },
    ];
    let minus = format_segments(&minus_source_map, '-', 2, 3, true);
    assert_eq!(minus.text, "100-101:-|<bsj>|201-201:-");
    assert!(minus.is_bsj);
}

#[test]
fn simulator_outward_truth_requires_clear_pair_offset() {
    let source_map: Vec<SourceBase> = (100..300)
        .map(|coord| SourceBase { coord, exon_idx: 0 })
        .collect();

    assert!(is_outward_facing_truth(&source_map, '-', 40, 70, 100));
    assert!(is_outward_facing_truth(&source_map, '-', 0, 100, 50));
    assert!(!is_outward_facing_truth(&source_map, '-', 40, 55, 100));
    assert!(!is_outward_facing_truth(&source_map, '-', 40, 40, 100));
    assert!(!is_outward_facing_truth(&source_map, '+', 0, 140, 100));
}

#[test]
fn long_circ_sampling_matches_generic_insert_distribution() {
    let args = base_args();
    let mut circ_rng = Lcg64::new(11);
    let mut generic_rng = Lcg64::new(11);

    for _ in 0..256 {
        assert_eq!(
            sample_circular_insert_len(480, &args, &mut circ_rng),
            sample_insert_len(&args, &mut generic_rng)
        );
    }
}

#[test]
fn simulator_output_contract_is_stable() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let output_dir = temp_dir.path().join("out");
    let prefix = output_dir.join("sim_contract");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());

    let summary = run(SimulateArgs {
        threads: 0,
        ref_fasta: ref_fasta.to_string_lossy().into_owned(),
        gtf: gtf.to_string_lossy().into_owned(),
        out_prefixes: vec![prefix.to_string_lossy().into_owned()],
        chrom: Some("chrTest".to_string()),
        circ_count: 10,
        switching_event: 0,
        circ_coverage: 8.0,
        linear_coverage: 0.01,
        scale: 0.5,
        read_len: 80,
        insert_len: 320,
        insert_sd: 60.0,
        insert_len_minor: 550,
        insert_sd_minor: 80.0,
        minor_insert_fraction: 0.10,
        error_rate: 0.002,
        exon_exclusive_rate: 0.25,
        ciri_long: None,
        allow_novel_loci: false,
        multi_isoform_ratio: 0.0,
        max_isoforms: 4,
        major_usage_min: 0.0,
        major_usage_max: 0.0,
        total_size: None,
        bsj_fraction: None,
        no_shuffle: false,
        seed: 5,
    })
    .expect("run simulator");

    assert_output_file_set(&output_dir);

    let isoforms = read_tsv(&prefix.with_extension("isoforms.tsv"), ISOFORM_HEADER);
    let reads = read_tsv(&prefix.with_extension("reads.tsv"), READS_HEADER);
    let annotation = fs::read_to_string(prefix.with_extension("annotation.gtf"))
        .expect("read filtered annotation");

    assert_eq!(isoforms.len(), 10);
    assert!(annotation.lines().all(|line| {
        let fields: Vec<&str> = line.split('\t').collect();
        fields.len() >= 3 && matches!(fields[2], "gene" | "transcript" | "exon")
    }));

    let circ_read_pairs_from_isoforms: usize = isoforms.iter().map(|row| parse_usize(row, 8)).sum();
    let bsj_read_pairs_from_isoforms: usize = isoforms.iter().map(|row| parse_usize(row, 9)).sum();
    let isoform_count: usize = isoforms.iter().map(|row| parse_usize(row, 10)).sum();
    let circ_read_pairs = reads.iter().filter(|row| row[1] != "NA").count();
    let linear_read_pairs = reads.iter().filter(|row| row[1] == "NA").count();
    let bsj_read_pairs = reads.iter().filter(|row| row[8] == "1").count();
    let outward_read_pairs = reads.iter().filter(|row| row[13] == "outward").count();
    let backward_read_pairs = reads.iter().filter(|row| row[13] == "backward").count();
    let bsj_reads = reads
        .iter()
        .map(|row| parse_usize(row, 10) + parse_usize(row, 12))
        .sum::<usize>();

    assert_eq!(circ_read_pairs_from_isoforms, circ_read_pairs);
    assert_eq!(bsj_read_pairs_from_isoforms, bsj_read_pairs);
    assert_eq!(linear_read_pairs, reads.len() - circ_read_pairs);
    for row in &reads {
        assert_eq!(
            parse_usize(row, 8),
            parse_usize(row, 10) | parse_usize(row, 12)
        );
        if row[13] == "bsj" {
            assert_eq!(row[8], "1");
        }
        if row[13] == "outward" {
            assert_eq!(row[7], "1");
            assert_eq!(row[8], "0");
            assert_eq!(row[10], "0");
            assert_eq!(row[12], "0");
        }
        if row[13] == "forward" {
            assert_eq!(row[8], "0");
        }
        if row[1] == "NA" {
            assert_eq!(row[3], "NA");
            assert_eq!(row[4], "NA");
            assert_eq!(row[6], "NA");
            assert_eq!(row[7], "0");
            assert_eq!(row[8], "0");
            assert_eq!(row[13], "forward");
        }
        if row[10] == "1" {
            assert!(row[9].contains("<bsj>"));
        }
        if row[12] == "1" {
            assert!(row[11].contains("<bsj>"));
        }
        assert!(!row[9].contains("chr"));
        assert!(!row[11].contains("chr"));
    }

    assert_eq!(
        fastq_record_count(&prefix.with_file_name("sim_contract_1.fq.gz")),
        reads.len()
    );
    assert_eq!(
        fastq_record_count(&prefix.with_file_name("sim_contract_2.fq.gz")),
        reads.len()
    );

    assert_eq!(summary.circ_count, isoforms.len());
    assert_eq!(summary.isoform_count, isoform_count);
    assert_eq!(summary.total_read_pairs, reads.len());
    assert_eq!(summary.circ_read_pairs, circ_read_pairs);
    assert_eq!(summary.linear_read_pairs, linear_read_pairs);
    assert_eq!(summary.bsj_reads, bsj_reads);
    assert_eq!(summary.bsj_read_pairs, bsj_read_pairs);
    assert!(
        outward_read_pairs > 0,
        "fixed simulator contract should contain pair-level outward truth"
    );
    assert_eq!(
        backward_read_pairs, 0,
        "simulator truth should not split BSJ-crossing reads into a separate backward class"
    );

    let bsj_pair_fraction_pct = bsj_read_pairs as f64 / reads.len() as f64 * 100.0;
    let expected_summary = format!(
        "Simulated {} circRNAs, {isoform_count} circular isoforms\n\
         Total {} read pairs, {circ_read_pairs} circRNA read pairs, {linear_read_pairs} linear read pairs\n\
         BSJ feature: {bsj_reads} reads / {bsj_read_pairs} read pairs ({bsj_pair_fraction_pct:.2}% of read pairs)",
        isoforms.len(),
        reads.len(),
    );
    assert_eq!(summary.to_string(), expected_summary);
}

#[test]
fn multi_sample_simulator_emits_isoform_switching_truth() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let output_dir = temp_dir.path().join("out");
    let sample_a = output_dir.join("sampleA");
    let sample_b = output_dir.join("sampleB");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());

    let summary = run(SimulateArgs {
        threads: 0,
        ref_fasta: ref_fasta.to_string_lossy().into_owned(),
        gtf: gtf.to_string_lossy().into_owned(),
        out_prefixes: vec![
            sample_a.to_string_lossy().into_owned(),
            sample_b.to_string_lossy().into_owned(),
        ],
        chrom: Some("chrTest".to_string()),
        circ_count: 8,
        switching_event: 3,
        circ_coverage: 80.0,
        linear_coverage: 0.0,
        scale: 0.0,
        read_len: 80,
        insert_len: 320,
        insert_sd: 60.0,
        insert_len_minor: 550,
        insert_sd_minor: 80.0,
        minor_insert_fraction: 0.10,
        error_rate: 0.002,
        exon_exclusive_rate: 0.25,
        ciri_long: None,
        allow_novel_loci: false,
        multi_isoform_ratio: 0.0,
        max_isoforms: 4,
        major_usage_min: 0.0,
        major_usage_max: 0.0,
        total_size: None,
        seed: 7,
        bsj_fraction: None,
        no_shuffle: false,
    })
    .expect("run multi-sample simulator");

    assert_eq!(summary.sample_count, 2);
    assert_eq!(summary.circ_count, 8);
    assert_eq!(
        read_tsv(&sample_a.with_extension("isoforms.tsv"), ISOFORM_HEADER).len(),
        read_tsv(&sample_b.with_extension("isoforms.tsv"), ISOFORM_HEADER).len()
    );
    assert!(sample_a.with_extension("usage.tsv").exists());
    assert!(sample_b.with_extension("usage.tsv").exists());

    let usage_a = read_tsv(&sample_a.with_extension("usage.tsv"), USAGE_HEADER);
    let usage_b = read_tsv(&sample_b.with_extension("usage.tsv"), USAGE_HEADER);
    assert_eq!(usage_a.len(), usage_b.len());
    let switching = inferred_switching_circs(&usage_a, &usage_b);
    assert_eq!(switching.len(), 3);
}

#[test]
fn multi_sample_switching_event_clamps_to_available_two_isoform_circs() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let output_dir = temp_dir.path().join("out");
    let sample_a = output_dir.join("sampleA");
    let sample_b = output_dir.join("sampleB");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());

    run(SimulateArgs {
        threads: 0,
        ref_fasta: ref_fasta.to_string_lossy().into_owned(),
        gtf: gtf.to_string_lossy().into_owned(),
        out_prefixes: vec![
            sample_a.to_string_lossy().into_owned(),
            sample_b.to_string_lossy().into_owned(),
        ],
        chrom: Some("chrTest".to_string()),
        circ_count: 3,
        switching_event: 100,
        circ_coverage: 40.0,
        linear_coverage: 0.0,
        scale: 0.0,
        read_len: 80,
        insert_len: 320,
        insert_sd: 60.0,
        insert_len_minor: 550,
        insert_sd_minor: 80.0,
        minor_insert_fraction: 0.10,
        error_rate: 0.002,
        exon_exclusive_rate: 0.25,
        ciri_long: None,
        allow_novel_loci: false,
        multi_isoform_ratio: 0.0,
        max_isoforms: 4,
        major_usage_min: 0.0,
        major_usage_max: 0.0,
        total_size: None,
        seed: 17,
        bsj_fraction: None,
        no_shuffle: false,
    })
    .expect("run multi-sample simulator with oversized switching target");

    let usage_a = read_tsv(&sample_a.with_extension("usage.tsv"), USAGE_HEADER);
    let usage_b = read_tsv(&sample_b.with_extension("usage.tsv"), USAGE_HEADER);
    let isoforms = read_tsv(&sample_a.with_extension("isoforms.tsv"), ISOFORM_HEADER);
    let available_two_isoform = isoforms
        .iter()
        .filter(|row| parse_usize(row, 10) >= 2)
        .count();
    let switching = inferred_switching_circs(&usage_a, &usage_b);
    assert_eq!(switching.len(), available_two_isoform);
    assert!(switching.len() <= 3);
}

fn inferred_switching_circs(sample_a: &[Vec<String>], sample_b: &[Vec<String>]) -> Vec<String> {
    use std::collections::BTreeMap;

    let mut by_sample: [BTreeMap<String, BTreeMap<String, f64>>; 2] =
        [BTreeMap::new(), BTreeMap::new()];
    for (target, rows) in by_sample.iter_mut().zip([sample_a, sample_b]) {
        for row in rows {
            target
                .entry(row[0].clone())
                .or_default()
                .insert(row[5].clone(), row[6].parse::<f64>().unwrap());
        }
    }
    by_sample[0]
        .iter()
        .filter_map(|(circ_id, usage_a)| {
            let usage_b = by_sample[1].get(circ_id)?;
            let major_a = usage_a
                .iter()
                .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())?;
            let major_b = usage_b
                .iter()
                .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())?;
            (major_a.0 != major_b.0).then(|| circ_id.clone())
        })
        .collect()
}

fn write_simulator_contract_fixture(dir: &Path) -> (PathBuf, PathBuf) {
    let ref_fasta = dir.join("contract.fa");
    let gtf = dir.join("contract.gtf");
    let reference = (0..20_000)
        .map(|idx| match idx % 4 {
            0 => 'A',
            1 => 'C',
            2 => 'G',
            _ => 'T',
        })
        .collect::<String>();
    fs::write(&ref_fasta, format!(">chrTest\n{reference}\n")).expect("write test FASTA");

    let mut gtf_text = String::new();
    for tx_idx in 0..12 {
        let gene_id = format!("gene{tx_idx}");
        let transcript_id = format!("tx{tx_idx}");
        let strand = if tx_idx % 2 == 0 { '+' } else { '-' };
        let tx_start = 100 + tx_idx * 1_200;
        let exon_count = 5usize;
        let exon_len = 120usize;
        let intron_len = 30usize;
        let tx_end = tx_start + (exon_count - 1) * (exon_len + intron_len) + exon_len - 1;
        let attrs = format!("gene_id \"{gene_id}\"; transcript_id \"{transcript_id}\";");
        gtf_text.push_str(&format!(
            "chrTest\tfixture\tgene\t{tx_start}\t{tx_end}\t.\t{strand}\t.\tgene_id \"{gene_id}\";\n"
        ));
        gtf_text.push_str(&format!(
            "chrTest\tfixture\ttranscript\t{tx_start}\t{tx_end}\t.\t{strand}\t.\t{attrs}\n"
        ));
        for exon_idx in 0..exon_count {
            let start = tx_start + exon_idx * (exon_len + intron_len);
            let end = start + exon_len - 1;
            gtf_text.push_str(&format!(
                "chrTest\tfixture\texon\t{start}\t{end}\t.\t{strand}\t.\t{attrs} exon_number \"{}\";\n",
                exon_idx + 1
            ));
        }
    }
    fs::write(&gtf, gtf_text).expect("write test GTF");
    (ref_fasta, gtf)
}

fn assert_output_file_set(output_dir: &Path) {
    let mut names: Vec<String> = fs::read_dir(output_dir)
        .expect("read simulator output directory")
        .map(|entry| {
            entry
                .expect("read simulator output entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    names.sort();

    let expected = vec![
        "sim_contract.annotation.gtf",
        "sim_contract.isoforms.tsv",
        "sim_contract.reads.tsv",
        "sim_contract_1.fq.gz",
        "sim_contract_2.fq.gz",
    ];
    assert_eq!(names, expected);
}

fn read_tsv(path: &Path, expected_header: &str) -> Vec<Vec<String>> {
    let content =
        fs::read_to_string(path).unwrap_or_else(|err| panic!("read TSV {}: {err}", path.display()));
    let mut lines = content.lines();
    assert_eq!(
        lines.next().unwrap_or_default(),
        expected_header,
        "unexpected header in {}",
        path.display()
    );
    lines
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

fn parse_usize(row: &[String], idx: usize) -> usize {
    row[idx]
        .parse()
        .unwrap_or_else(|err| panic!("parse usize from column {idx} value {:?}: {err}", row[idx]))
}

fn fastq_record_count(path: &Path) -> usize {
    let content = read_fastq_text(path);
    let line_count = content.lines().count();
    assert_eq!(line_count % 4, 0, "FASTQ line count must be divisible by 4");
    line_count / 4
}

fn read_fastq_text(path: &Path) -> String {
    if path.extension().and_then(|ext| ext.to_str()) == Some("gz") {
        let output = Command::new("gzip")
            .arg("-dc")
            .arg(path)
            .output()
            .unwrap_or_else(|err| panic!("run gzip -dc {}: {err}", path.display()));
        assert!(
            output.status.success(),
            "gzip -dc {} exited with {}",
            path.display(),
            output.status
        );
        String::from_utf8(output.stdout)
            .unwrap_or_else(|err| panic!("decode FASTQ {} as UTF-8: {err}", path.display()))
    } else {
        fs::read_to_string(path)
            .unwrap_or_else(|err| panic!("read FASTQ {}: {err}", path.display()))
    }
}

/// Writes a circ GTF covering matched, circ-only, and short-isoform loci.
///
/// Gene0 (strand +, exons at 100-219/250-369/400-519/550-669/700-819) and
/// gene1 (strand -, exons at 1300-1419/1450-1569/...) come from the shared
/// contract fixture, so coordinate reconciliation has real annotation to hit.
fn write_ciri_long_fixture(dir: &Path) -> PathBuf {
    let circ_gtf = dir.join("circs.gtf");
    let mut gtf_text = String::new();
    let emit_isoform = |text: &mut String,
                        gene_id: &str,
                        tx_id: &str,
                        strand: char,
                        exons: &[(usize, usize)]| {
        let start = exons.iter().map(|exon| exon.0).min().unwrap();
        let end = exons.iter().map(|exon| exon.1).max().unwrap();
        let attrs = format!("gene_id \"{gene_id}\"; transcript_id \"{tx_id}\";");
        text.push_str(&format!(
            "chrTest\tcircfix\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{attrs}\n"
        ));
        for (idx, (exon_start, exon_end)) in exons.iter().enumerate() {
            text.push_str(&format!(
                "chrTest\tcircfix\texon\t{exon_start}\t{exon_end}\t.\t{strand}\t.\t{attrs} exon_number \"{}\";\n",
                idx + 1
            ));
        }
    };
    emit_isoform(
        &mut gtf_text,
        "circA",
        "circA.iso1",
        '+',
        &[(100, 219), (250, 369), (400, 519)],
    );
    // Shares the gene0 locus but ends with an exon absent from the annotation,
    // exercising the circ-only `*` truth flag on an otherwise matched locus.
    emit_isoform(
        &mut gtf_text,
        "circA",
        "circA.iso2",
        '+',
        &[(100, 219), (250, 369), (400, 519), (900, 999)],
    );
    emit_isoform(
        &mut gtf_text,
        "circB",
        "circB.iso1",
        '-',
        &[(1300, 1419), (1450, 1569)],
    );
    // Intergenic locus: no annotation overlap, so reconciliation must call it
    // unmatched and either fail the run or keep it as a circ-only locus.
    emit_isoform(&mut gtf_text, "circC", "circC.iso1", '+', &[(15000, 15099)]);
    // Too short for the 80 bp read length, so the whole locus must be dropped.
    emit_isoform(&mut gtf_text, "circD", "circD.iso1", '+', &[(16000, 16059)]);
    fs::write(&circ_gtf, gtf_text).expect("write circ GTF fixture");
    circ_gtf
}

fn ciri_long_args(
    ref_fasta: &Path,
    anno: &Path,
    circ_gtf: &Path,
    prefix: &Path,
    allow_unmatched: bool,
) -> SimulateArgs {
    let mut args = base_args();
    args.ref_fasta = ref_fasta.to_string_lossy().into_owned();
    args.gtf = anno.to_string_lossy().into_owned();
    args.ciri_long = Some(circ_gtf.to_string_lossy().into_owned());
    args.allow_novel_loci = allow_unmatched;
    args.out_prefixes = vec![prefix.to_string_lossy().into_owned()];
    args.chrom = Some("chrTest".to_string());
    args.read_len = 80;
    args.linear_coverage = 0.01;
    args
}

#[test]
fn ciri_long_mode_reconciles_genes_and_flags_circ_only_exons() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let output_dir = temp_dir.path().join("out");
    let prefix = output_dir.join("sim_ciri_long");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());
    let circ_gtf = write_ciri_long_fixture(temp_dir.path());

    let summary = run(ciri_long_args(&ref_fasta, &gtf, &circ_gtf, &prefix, true))
        .expect("run simulator in ciri-long mode");

    let isoforms = read_tsv(&prefix.with_extension("isoforms.tsv"), ISOFORM_HEADER);
    let reads = read_tsv(&prefix.with_extension("reads.tsv"), READS_HEADER);
    let mut output_files: Vec<String> = fs::read_dir(&output_dir)
        .expect("read ciri-long output directory")
        .map(|entry| {
            entry
                .expect("read ciri-long output entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    output_files.sort();
    assert_eq!(
        output_files,
        vec![
            "sim_ciri_long.annotation.gtf",
            "sim_ciri_long.isoforms.tsv",
            "sim_ciri_long.reads.tsv",
            "sim_ciri_long_1.fq.gz",
            "sim_ciri_long_2.fq.gz",
        ]
    );

    // circD (60 bp < 80 bp read length) is dropped; the other three loci stay.
    assert_eq!(summary.circ_count, 3);
    let by_circ: std::collections::HashMap<&str, &Vec<String>> =
        isoforms.iter().map(|row| (row[0].as_str(), row)).collect();
    let circ_a = by_circ.get("circA").expect("circA in isoform truth");
    assert_eq!(
        circ_a[5], "gene0",
        "circA must reconcile to gene0 by overlap"
    );
    let circ_b = by_circ.get("circB").expect("circB in isoform truth");
    assert_eq!(
        circ_b[5], "gene1",
        "circB must reconcile to gene1 by overlap"
    );
    let circ_c = by_circ.get("circC").expect("circC in isoform truth");
    assert_eq!(
        circ_c[5], "circC",
        "allowed unmatched loci keep their external id as gene_id"
    );
    assert!(
        circ_a[11].contains("900-999:+*"),
        "annotation-absent exon must carry the circ-only flag: {}",
        circ_a[11]
    );
    assert!(
        !circ_a[11].contains("100-219:+*"),
        "annotation-shared exons must not be marked circ-only"
    );
    assert!(
        isoforms.iter().all(|row| row[0] != "circD"),
        "short-isoform locus must be dropped from truth"
    );
    assert!(
        reads
            .iter()
            .all(|row| row[1] == "NA" || row[1].starts_with("circ")),
        "every circular read must reference an external circ locus id"
    );

    // Circ-anno mode keeps the linear annotation intact: 12 genes with
    // gene+transcript+5 exon rows each, no random exclusive deletion.
    let annotation = fs::read_to_string(prefix.with_extension("annotation.gtf"))
        .expect("read annotation in ciri-long mode");
    assert_eq!(annotation.lines().count(), 12 * 7);
}

#[test]
fn ciri_long_mode_fails_on_unmatched_loci_without_explicit_flag() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let output_dir = temp_dir.path().join("out");
    let prefix = output_dir.join("sim_ciri_long_strict");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());
    let circ_gtf = write_ciri_long_fixture(temp_dir.path());

    let err = run(ciri_long_args(&ref_fasta, &gtf, &circ_gtf, &prefix, false))
        .expect_err("unmatched circ loci must fail without --allow-novel-loci");

    let message = err.to_string();
    assert!(message.contains("--allow-unmatched-circ"));
    assert!(message.contains("circC"));
}

#[test]
fn multi_isoform_expansion_adds_synthetic_skipping_chains() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let output_dir = temp_dir.path().join("out");
    let prefix = output_dir.join("sim_multi_iso");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());
    let circ_gtf = write_ciri_long_fixture(temp_dir.path());

    let mut args = ciri_long_args(&ref_fasta, &gtf, &circ_gtf, &prefix, true);
    args.multi_isoform_ratio = 1.0;
    args.max_isoforms = 4;
    let summary = run(args).expect("run simulator with multi-isoform expansion");

    let isoforms = read_tsv(&prefix.with_extension("isoforms.tsv"), ISOFORM_HEADER);
    let row_a = isoforms
        .iter()
        .find(|row| row[0] == "circA")
        .expect("circA present");
    let iso_ids: Vec<&str> = row_a[11]
        .split(';')
        .map(|token| token.split('=').next().expect("isoform token"))
        .collect();
    assert!(
        iso_ids.iter().any(|id| id.ends_with(".syn1")),
        "synthetic chains must be present: {}",
        row_a[11]
    );
    // Exon skipping preserves BSJ boundaries: locus span stays 100..999.
    assert_eq!(row_a[2], "100");
    assert_eq!(row_a[3], "999");
    assert!(
        summary.isoform_count >= 5,
        "circA base 2 + >=1 synthetic + circB + circC: {}",
        summary.isoform_count
    );
    // truth chains carry the syn ids so downstream tools join by id.
    let reads = read_tsv(&prefix.with_extension("reads.tsv"), READS_HEADER);
    let syn_reads = reads.iter().filter(|row| row[6].contains(".syn")).count();
    assert!(syn_reads > 0, "synthetic isoforms must emit reads");
}

#[test]
fn target_total_gbp_fills_linear_background_exactly() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let output_dir = temp_dir.path().join("out");
    let prefix = output_dir.join("sim_budget");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());

    let mut args = base_args();
    args.ref_fasta = ref_fasta.to_string_lossy().into_owned();
    args.gtf = gtf.to_string_lossy().into_owned();
    args.out_prefixes = vec![prefix.to_string_lossy().into_owned()];
    args.chrom = Some("chrTest".to_string());
    args.circ_coverage = 40.0;
    // Keep the Gaussian noise knob on purpose: the auto fill must bypass it,
    // otherwise the written total would drift away from the budget.
    args.scale = 0.5;
    args.linear_coverage = 0.0;
    args.total_size = Some("0.001G".to_string()); // floor(1e6 / 300) = 3333 PE150 pairs
    let summary = run(args).expect("run budget simulator");

    assert_eq!(summary.total_read_pairs, 3333);
    assert_eq!(summary.linear_read_pairs, 3333 - summary.circ_read_pairs);
    assert!(summary.circ_read_pairs > 0);
    assert!(summary.linear_read_pairs > 0);
    assert!(summary.to_string().contains("% of read pairs"));
}

#[test]
fn shuffled_output_interleaves_circ_and_linear_reads_and_reproduces() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let output_dir = temp_dir.path().join("out");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());

    let run_once = |prefix: &Path| {
        let mut args = base_args();
        args.ref_fasta = ref_fasta.to_string_lossy().into_owned();
        args.gtf = gtf.to_string_lossy().into_owned();
        args.out_prefixes = vec![prefix.to_string_lossy().into_owned()];
        args.chrom = Some("chrTest".to_string());
        // The interleaving assertion below samples the first quarter of the
        // output, so both origins need enough reads for the property to hold
        // with overwhelming probability instead of depending on a lucky draw.
        args.circ_coverage = 80.0;
        args.linear_coverage = 2.0;
        run(args).expect("run simulator for shuffle test")
    };

    let prefix_a = output_dir.join("shuf_a");
    let prefix_b = output_dir.join("shuf_b");
    let summary_a = run_once(&prefix_a);
    let summary_b = run_once(&prefix_b);
    // Persist the compressed output outside the tempdir so a failure keeps
    // the artifact inspectable.
    fs::copy(
        prefix_a.with_file_name("shuf_a_1.fq.gz"),
        "/tmp/shuffle_test_persist_a.fq.gz",
    )
    .expect("persist fq.gz");

    let reads_a = read_tsv(&prefix_a.with_extension("reads.tsv"), READS_HEADER);
    let reads_b = read_tsv(&prefix_b.with_extension("reads.tsv"), READS_HEADER);
    // Same seed must reproduce the same shuffled order byte-for-byte.
    assert_eq!(summary_a, summary_b);
    assert_eq!(reads_a, reads_b);

    // The shuffle must interleave origins: under the pre-shuffle streaming
    // order every circ read sat in the file head. Sample the first quarter of
    // the truth rows and require both origins to be present.
    let first_quarter = &reads_a[..reads_a.len() / 4];
    let circ = first_quarter.iter().filter(|row| row[1] != "NA").count();
    let linear = first_quarter.iter().filter(|row| row[1] == "NA").count();
    assert!(
        circ > 0,
        "circ reads missing from the file head after shuffle"
    );
    assert!(
        linear > 0,
        "linear reads missing from the file head after shuffle"
    );

    // Record integrity: triplet counts and the fastq/truth id order stay in
    // lockstep after the bucketed reorder.
    let fq_ids = fastq_record_ids(&prefix_a.with_file_name("shuf_a_1.fq.gz"));
    let truth_ids: Vec<&str> = reads_a.iter().map(|row| &row[0][..]).collect();
    assert_eq!(fq_ids.len(), truth_ids.len());
    for (fq_id, truth_id) in fq_ids.iter().zip(truth_ids.iter()) {
        assert_eq!(
            fq_id.trim_end_matches("/1"),
            *truth_id,
            "FASTQ record order must match truth order"
        );
    }
}

fn fastq_record_ids(path: &Path) -> Vec<String> {
    read_fastq_text(path)
        .lines()
        .enumerate()
        .filter(|(idx, _)| idx % 4 == 0)
        .map(|(_, header)| {
            header
                .split(' ')
                .next()
                .unwrap()
                .trim_start_matches('@')
                .to_string()
        })
        .collect()
}

/// Builds a two-locus CIRI-long circ GTF with explicit `bsj_reads` expression
/// attributes so per-locus depth weighting and `--bsj-fraction` calibration
/// can be checked against exact pair-count formulas. Both loci span the full
/// 720 bp transcript extent of contract-fixture genes, so each locus is a
/// single 720 bp exon matching one annotation gene by exon overlap.
fn write_ciri_long_expression_fixture(dir: &Path) -> PathBuf {
    let circ_gtf = dir.join("circs_expr.gtf");
    let mut gtf_text = String::new();
    let emit_locus = |text: &mut String,
                      gene_id: &str,
                      tx_id: &str,
                      strand: char,
                      start: usize,
                      end: usize,
                      bsj_reads: u64| {
        let attrs =
            format!("gene_id \"{gene_id}\"; transcript_id \"{tx_id}\"; bsj_reads \"{bsj_reads}\";");
        text.push_str(&format!(
            "chrTest\tcircexpr\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{attrs}\n"
        ));
        text.push_str(&format!(
            "chrTest\tcircexpr\texon\t{start}\t{end}\t.\t{strand}\t.\t{attrs} exon_number \"1\";\n"
        ));
    };
    emit_locus(&mut gtf_text, "circHi", "circHi.iso1", '+', 100, 819, 200);
    emit_locus(&mut gtf_text, "circLo", "circLo.iso1", '-', 1300, 2019, 20);
    fs::write(&circ_gtf, gtf_text).expect("write circ GTF fixture");
    circ_gtf
}

/// Builds CIRI-long args over the expression fixture with `--total-size`
/// calibration knobs so each test only overrides what it exercises.
fn expression_args(ref_fasta: &Path, anno: &Path, circ_gtf: &Path, prefix: &Path) -> SimulateArgs {
    let mut args = base_args();
    args.ref_fasta = ref_fasta.to_string_lossy().into_owned();
    args.gtf = anno.to_string_lossy().into_owned();
    args.ciri_long = Some(circ_gtf.to_string_lossy().into_owned());
    args.out_prefixes = vec![prefix.to_string_lossy().into_owned()];
    args.chrom = Some("chrTest".to_string());
    args.linear_coverage = 0.0;
    args
}

#[test]
fn ciri_long_depth_follows_bsj_reads_attribute() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let prefix = temp_dir.path().join("out").join("sim_expr");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());
    let circ_gtf = write_ciri_long_expression_fixture(temp_dir.path());
    let args = expression_args(&ref_fasta, &gtf, &circ_gtf, &prefix);

    let summary = run(args).expect("run expression-weighted simulator");

    // Depth = raw bsj_reads (no Gaussian noise in CIRI-long mode), so
    // pair counts follow round(L * depth / (2 * read_len)) exactly:
    // 720 * 200 / 300 = 480 and 720 * 20 / 300 = 48.
    assert_eq!(summary.circ_count, 2);
    let isoforms = read_tsv(&prefix.with_extension("isoforms.tsv"), ISOFORM_HEADER);
    let count_for = |circ_id: &str| -> usize {
        isoforms
            .iter()
            .find(|row| row[0] == circ_id)
            .map(|row| parse_usize(row, 8))
            .expect("expression fixture locus present")
    };
    assert_eq!(count_for("circHi"), 480);
    assert_eq!(count_for("circLo"), 48);
    assert_eq!(summary.circ_read_pairs, 528);
}

#[test]
fn bsj_fraction_calibration_hits_target_fraction() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let prefix = temp_dir.path().join("out").join("sim_fraction");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());
    let circ_gtf = write_ciri_long_expression_fixture(temp_dir.path());
    let mut args = expression_args(&ref_fasta, &gtf, &circ_gtf, &prefix);
    args.total_size = Some("0.002G".to_string()); // floor(2e6 / 300) = 6666 pairs
    args.bsj_fraction = Some(0.02);

    let summary = run(args).expect("run bsj-fraction calibrated simulator");

    // The solve rescales both locus depths by one global factor, so the
    // 10:1 expression ratio between circHi and circLo must survive.
    let isoforms = read_tsv(&prefix.with_extension("isoforms.tsv"), ISOFORM_HEADER);
    let hi = isoforms
        .iter()
        .find(|row| row[0] == "circHi")
        .expect("circHi");
    let lo = isoforms
        .iter()
        .find(|row| row[0] == "circLo")
        .expect("circLo");
    let hi_pairs = parse_usize(hi, 8);
    let lo_pairs = parse_usize(lo, 8);
    assert!(
        hi_pairs > lo_pairs * 5,
        "expression ratio must survive calibration: hi={hi_pairs} lo={lo_pairs}"
    );
    // Total-size is a hard contract; the fraction target is a planning
    // estimate evaluated against sampling variance, so allow 30% relative
    // slack at this small scale while asserting the total exactly.
    assert_eq!(summary.total_read_pairs, 6666);
    let achieved = summary.bsj_read_pairs as f64 / summary.total_read_pairs as f64;
    let deviation = (achieved - 0.02).abs() / 0.02;
    assert!(
        deviation < 0.3,
        "achieved BSJ fraction {achieved:.4} drifted {deviation:.0}% from target 0.02"
    );
}

#[test]
fn bsj_fraction_validation_requires_ciri_long_and_total_size() {
    let temp_dir = tempfile::tempdir().expect("create temporary simulator output directory");
    let prefix = temp_dir.path().join("out").join("sim_invalid");
    let (ref_fasta, gtf) = write_simulator_contract_fixture(temp_dir.path());

    // Without --ciri-long there is no per-locus expression model to scale.
    let mut no_ciri_long = base_args();
    no_ciri_long.ref_fasta = ref_fasta.to_string_lossy().into_owned();
    no_ciri_long.gtf = gtf.to_string_lossy().into_owned();
    no_ciri_long.out_prefixes = vec![prefix.to_string_lossy().into_owned()];
    no_ciri_long.bsj_fraction = Some(0.01);
    let err = run(no_ciri_long).expect_err("bsj-fraction must require --ciri-long");
    assert!(err.to_string().contains("--ciri-long"), "{err}");

    // Without --total-size the pair budget is unfixed and the fraction is
    // not well-defined.
    let circ_gtf = write_ciri_long_expression_fixture(temp_dir.path());
    let mut no_total = base_args();
    no_total.ref_fasta = ref_fasta.to_string_lossy().into_owned();
    no_total.gtf = gtf.to_string_lossy().into_owned();
    no_total.out_prefixes = vec![prefix.to_string_lossy().into_owned()];
    no_total.ciri_long = Some(circ_gtf.to_string_lossy().into_owned());
    no_total.bsj_fraction = Some(0.01);
    let err = run(no_total).expect_err("bsj-fraction must require --total-size");
    assert!(err.to_string().contains("--total-size"), "{err}");

    // Out-of-range fractions are rejected up front.
    let mut out_of_range = base_args();
    out_of_range.ref_fasta = ref_fasta.to_string_lossy().into_owned();
    out_of_range.gtf = gtf.to_string_lossy().into_owned();
    out_of_range.out_prefixes = vec![prefix.to_string_lossy().into_owned()];
    out_of_range.ciri_long = Some(circ_gtf.to_string_lossy().into_owned());
    out_of_range.total_size = Some("0.002G".to_string());
    out_of_range.bsj_fraction = Some(1.5);
    let err = run(out_of_range).expect_err("bsj-fraction must be in (0, 1]");
    assert!(err.to_string().contains("(0, 1]"), "{err}");
}
