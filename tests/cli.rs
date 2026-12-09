use flate2::{write::GzEncoder, Compression};
use serde_json::Value;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output};

fn sequences(start: usize, count: usize, dark: bool) -> Vec<String> {
    let white: Vec<_> = include_str!("../assets/barcode_whitelist.txt")
        .lines()
        .collect();
    (start..start + count)
        .map(|i| {
            if dark {
                format!("{}{}", white[i], white[200 + i])
            } else {
                format!("TCTGCG{}CCTTCC{}", white[i], white[200 + i])
            }
        })
        .collect()
}

fn fastq(path: &Path, sequences: &[String], gzip: bool, quality: char) {
    let mut body = String::new();
    for (i, seq) in sequences.iter().enumerate() {
        for duplicate in 0..3 {
            body.push_str(&format!(
                "@read{i}_{duplicate}\n{seq}\n+\n{}\n",
                quality.to_string().repeat(seq.len())
            ));
        }
    }
    let bytes = if gzip {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(body.as_bytes()).unwrap();
        encoder.finish().unwrap()
    } else {
        body.into_bytes()
    };
    fs::write(path, bytes).unwrap();
}

fn write_library(dir: &Path, files: Vec<(&str, Vec<String>, bool, char)>) {
    fs::create_dir_all(dir).unwrap();
    for (name, seqs, gzip, quality) in &files {
        fastq(&dir.join(name), seqs, *gzip, *quality);
    }
}

fn run(args: &[String]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_library-pair-check"))
        .args(args)
        .output()
        .unwrap()
}

fn base_args(root: &Path, output: &Path) -> Vec<String> {
    vec![
        "--input".into(),
        root.display().to_string(),
        "--output".into(),
        output.display().to_string(),
    ]
}

fn report(out_dir: &Path) -> Value {
    serde_json::from_slice(&fs::read(out_dir.join("report.json")).unwrap()).unwrap()
}

/// Compare reports while ignoring the diagnostic timings field.
fn without_timings(value: &Value) -> Value {
    let mut copy = value.clone();
    copy.as_object_mut().unwrap().remove("timings");
    copy
}

fn sample_result<'a>(report: &'a Value, sample: &str) -> &'a Value {
    report["results"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["sample"] == sample)
        .unwrap()
}

fn library<'a>(report: &'a Value, name: &str) -> &'a Value {
    report["libraries"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name)
        .unwrap()
}

#[test]
fn all_reads_by_default_confirm_expected_and_swapped_pairings() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    // Three samples: A/B oligo files are swapped, C is paired correctly.
    write_library(
        &root.join("SampleA/cDNA"),
        vec![
            ("S1_L001_R1_001.fq", sequences(0, 60, false), false, 'I'),
            ("S1_L002_R1_001.fq.gz", sequences(60, 60, true), true, 'I'),
            ("S1_L001_R2_001.fq", sequences(0, 1, false), false, 'I'),
        ],
    );
    write_library(
        &root.join("SampleA/oligo"),
        vec![("S1_L001_R1_001.fq.gz", sequences(200, 120, true), true, 'I')],
    );
    write_library(
        &root.join("SampleB/cDNA"),
        vec![("S2_L001_R1_001.fq", sequences(200, 120, false), false, 'I')],
    );
    write_library(
        &root.join("SampleB/oligo"),
        vec![("S2_L001_R1_001.fq.gz", sequences(0, 120, true), true, 'I')],
    );
    write_library(
        &root.join("SampleC/cDNA"),
        vec![("S3_L001_R1_001.fq", sequences(400, 120, false), false, 'I')],
    );
    write_library(
        &root.join("SampleC/oligo"),
        vec![("S3_L001_R1_001.fq", sequences(400, 120, true), false, 'I')],
    );
    let output = root.join("out");
    let args = base_args(root, &output);
    let result = run(&args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report = report(&output);
    assert!(result.stderr.is_empty());
    let stdout = String::from_utf8_lossy(&result.stdout);
    let scan_reads = report["timings"]["scanned_records"].as_u64().unwrap();
    let progress: Vec<_> = stdout
        .lines()
        .filter(|line| line.starts_with("[Progress]"))
        .collect();
    assert_eq!(progress, [
        "[Progress] Discovering input FASTQ files...".to_owned(),
        format!("[Progress] Scanning 7 FASTQ file(s) from 3 sample(s) with {} thread(s) (C4, physical R1)...", report["timings"]["threads"]),
        format!("[Progress] Scan complete: 7/7 files, {scan_reads} reads. Comparing libraries..."),
        "[Progress] Comparison complete. Writing reports...".to_owned(),
    ]);
    assert!(stdout.contains("Sample"));
    assert!(stdout.contains("SUSPECTED_MISMATCH"));
    assert!(!stdout.contains("SWAPPED"));
    assert!(stdout.contains("OK"));
    assert!(stdout.contains("ExpCos"));
    assert!(stdout.contains("PrefCos"));
    assert!(stdout.contains("mutual_swap_with=SampleB"));
    assert!(stdout.contains("[C4 R1]"));
    assert!(stdout.contains("Summary: 3 sample(s) (1 ok, 2 suspected mismatch, 0 unresolved, 0 expected candidate missing) [C4 R1]"));
    assert!(stdout.contains("Output:"));
    assert!(stdout.contains("(report.json, pairs.tsv, report.html)"));
    assert!(output.join("report.json").is_file());
    let tsv = fs::read_to_string(output.join("pairs.tsv")).unwrap();
    let mut tsv_lines = tsv.lines();
    let header = tsv_lines.next().unwrap();
    assert!(header.ends_with("\tpreferred_pair\tpairing_status"));
    let mut selected = Vec::new();
    for line in tsv_lines {
        let cells: Vec<_> = line.split('\t').collect();
        assert_eq!(cells.len(), header.split('\t').count());
        if cells[cells.len() - 2] == "true" {
            assert_eq!(cells[cells.len() - 1], "cosine_preferred_unvalidated");
            selected.push((cells[0], cells[1], cells[2]));
        }
    }
    assert_eq!(
        selected,
        [
            ("SampleA/cDNA", "SampleB/oligo", "false"),
            ("SampleB/cDNA", "SampleA/oligo", "false"),
            ("SampleC/cDNA", "SampleC/oligo", "true"),
        ]
    );
    assert!(output.join("report.html").is_file());
    assert_eq!(report["schema_version"], 11);
    assert_eq!(
        report["method"],
        "exact_whitelisted_CB1_CB2_v11_raw_cosine_decision"
    );
    assert!(sample_result(&report, "SampleA")["metric_leaders"]["top_barcode_jaccard"].is_array());
    assert_eq!(report["summary"]["total_samples"], 3);
    assert_eq!(report["summary"]["expected_pair_supported"], 1);
    assert_eq!(report["summary"]["suspected_cross_sample_pairing"], 2);
    assert_eq!(report["summary"]["unresolved"], 0);
    assert_eq!(report["settings"]["reads_per_file"], 0);
    assert_eq!(report["settings"]["min_support"], 3);
    let cdna_a = library(&report, "SampleA/cDNA");
    assert_eq!(cdna_a["supported_barcodes"], 120);
    assert_eq!(cdna_a["files"][0]["layout"], "standard");
    assert_eq!(cdna_a["files"][1]["layout"], "dark");
    assert_eq!(cdna_a["files"][0]["input_fully_scanned"], true);
    assert_eq!(cdna_a["files"][0]["record_limit_reached"], false);
    assert_eq!(
        report["pairs"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|p| p["expected_pair"].as_bool().unwrap())
            .count(),
        3
    );
    assert_eq!(
        sample_result(&report, "SampleA")["status"],
        "cosine_preferred_unvalidated"
    );
    assert_eq!(
        sample_result(&report, "SampleA")["assessment"],
        "suspected_cross_sample_pairing"
    );
    assert_eq!(
        sample_result(&report, "SampleA")["preferred_oligo"],
        "SampleB/oligo"
    );
    assert_eq!(
        sample_result(&report, "SampleA")["mutual_swap_with"],
        "SampleB"
    );
    assert_eq!(
        sample_result(&report, "SampleB")["mutual_swap_with"],
        "SampleA"
    );
    assert_eq!(
        sample_result(&report, "SampleC")["assessment"],
        "expected_pair_supported"
    );
    assert!(sample_result(&report, "SampleC")["mutual_swap_with"].is_null());
    // Existing output is overwritten by default, with the same content.
    let second = run(&args);
    assert!(
        second.status.success(),
        "{}",
        String::from_utf8_lossy(&second.stderr)
    );
    let overwritten: Value =
        serde_json::from_slice(&fs::read(output.join("report.json")).unwrap()).unwrap();
    assert_eq!(without_timings(&report), without_timings(&overwritten));
}

#[test]
fn low_quality_and_zero_denominators_do_not_produce_a_match() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    write_library(
        &root.join("SampleA/cDNA"),
        vec![("S1_L001_R1_001.fq", sequences(0, 24, true), false, '!')],
    );
    write_library(
        &root.join("SampleA/oligo"),
        vec![("S1_L001_R1_001.fq", sequences(0, 24, true), false, 'I')],
    );
    let output = dir.path().join("report.json");
    let mut args = base_args(root, &output);
    let failed = run(&args);
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("layout detection inconclusive"));
    assert!(!output.exists());
    args.extend([
        "--cdna-layout".into(),
        "dark".into(),
        "--oligo-layout".into(),
        "dark".into(),
    ]);
    let out = run(&args);
    assert!(out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).contains("low_quality"));
    let report = report(&output);
    assert_eq!(
        library(&report, "SampleA/cDNA")["files"][0]["low_quality_barcode"],
        72
    );
    assert!(report["pairs"][0]["cdna_read_coverage"].is_null());
    assert_eq!(report["results"][0]["status"], "insufficient_data");
    assert_eq!(report["results"][0]["assessment"], "unresolved");
}

#[test]
fn duplicate_inputs_and_truncated_gzip_fail_without_replacing_the_report() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("samples");
    write_library(
        &root.join("SampleA/cDNA"),
        vec![("S1_L001_R1_001.fq", sequences(0, 24, true), false, 'I')],
    );
    let oligo_dir = root.join("SampleA/oligo");
    write_library(
        &oligo_dir,
        vec![("S1_L001_R1_001.fq.gz", sequences(0, 24, true), true, 'I')],
    );
    let output = dir.path().join("out");
    fs::create_dir_all(&output).unwrap();
    let existing_json = output.join("report.json");
    fs::write(&existing_json, "preserve me").unwrap();
    let make_args = |inputs: &[&Path]| -> Vec<String> {
        let mut args = Vec::new();
        for input in inputs {
            args.extend(["--input".into(), input.display().to_string()]);
        }
        args.extend(["--output".into(), output.display().to_string()]);
        args
    };
    let duplicate = run(&make_args(&[&root, &root]));
    assert!(!duplicate.status.success());
    assert!(String::from_utf8_lossy(&duplicate.stderr).contains("duplicate sample name"));
    let oligo = oligo_dir.join("S1_L001_R1_001.fq.gz");
    let mut gzip = fs::read(&oligo).unwrap();
    gzip.truncate(gzip.len() - 8);
    fs::write(&oligo, gzip).unwrap();
    assert!(!run(&make_args(&[&root])).status.success());
    assert_eq!(fs::read_to_string(&existing_json).unwrap(), "preserve me");
}

#[test]
fn reads_limit_stops_early_and_all_reads_is_reproducible() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("samples");
    write_library(
        &root.join("SampleA/cDNA"),
        vec![("S1_L001_R1_001.fq", sequences(0, 200, false), false, 'I')],
    );
    let mut reordered = sequences(100, 100, true);
    reordered.extend(sequences(0, 100, true));
    write_library(
        &root.join("SampleA/oligo"),
        vec![("S1_L001_R1_001.fq", reordered.clone(), false, 'I')],
    );
    let output = dir.path().join("result.json");
    let mut limited = base_args(&root, &output);
    limited.extend(["--reads".into(), "300".into()]);
    assert!(run(&limited).status.success());
    let limited_report = report(&output);
    assert_eq!(
        library(&limited_report, "SampleA/cDNA")["files"][0]["scanned_records"],
        300
    );
    assert_eq!(
        library(&limited_report, "SampleA/cDNA")["files"][0]["input_fully_scanned"],
        false
    );
    assert_eq!(
        library(&limited_report, "SampleA/cDNA")["files"][0]["record_limit_reached"],
        true
    );
    assert_eq!(limited_report["pairs"][0]["cdna_read_coverage"], 0.0);

    let all = base_args(&root, &output);
    assert!(run(&all).status.success());
    let first = fs::read(output.join("report.json")).unwrap();
    let all_report: Value = serde_json::from_slice(&first).unwrap();
    assert!(
        all_report["pairs"][0]["cdna_read_coverage"]
            .as_f64()
            .unwrap()
            > 0.6
    );
    assert_eq!(
        library(&all_report, "SampleA/cDNA")["files"][0]["scanned_records"],
        600
    );
    assert_eq!(
        library(&all_report, "SampleA/cDNA")["files"][0]["input_fully_scanned"],
        true
    );
    assert!(run(&all).status.success());
    let second: Value =
        serde_json::from_slice(&fs::read(output.join("report.json")).unwrap()).unwrap();
    assert_eq!(without_timings(&all_report), without_timings(&second));
    let mut explicit_zero = base_args(&root, &output);
    explicit_zero.extend(["--reads".into(), "0".into()]);
    assert!(run(&explicit_zero).status.success());
    assert_eq!(
        without_timings(&all_report),
        without_timings(&report(&output)),
        "--reads 0 must match the default all-reads run"
    );

    // Adding another sample must not change an existing library's counts.
    write_library(
        &root.join("SampleB/cDNA"),
        vec![("S2_L001_R1_001.fq", sequences(0, 200, false), false, 'I')],
    );
    write_library(
        &root.join("SampleB/oligo"),
        vec![("S2_L001_R1_001.fq", reordered, false, 'I')],
    );
    assert!(run(&all).status.success());
    let expanded = report(&output);
    let same = library(&expanded, "SampleA/cDNA");
    assert_eq!(same, library(&all_report, "SampleA/cDNA"));
}

#[test]
fn reads_limit_distinguishes_before_at_and_after_eof() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("samples");
    write_library(
        &root.join("SampleA/cDNA"),
        vec![("lane_R1.fq", sequences(0, 120, true), false, 'I')],
    );
    write_library(
        &root.join("SampleA/oligo"),
        vec![("lane_R1.fq.gz", sequences(0, 120, true), true, 'I')],
    );
    let output = dir.path().join("out");
    for (cap, limited_files) in [(359, 2), (360, 0), (361, 0)] {
        let mut args = base_args(&root, &output);
        args.extend(["--reads".into(), cap.to_string()]);
        // Exercise both the auto probe and the explicit-layout scan loop.
        args.extend(["--oligo-layout".into(), "dark".into()]);
        let result = run(&args);
        assert!(result.status.success(), "{:?}", result.stderr);
        let value = report(&output);
        for name in ["SampleA/cDNA", "SampleA/oligo"] {
            let file = &library(&value, name)["files"][0];
            assert_eq!(file["scanned_records"], cap.min(360));
            assert_eq!(file["input_fully_scanned"], limited_files == 0);
            assert_eq!(file["record_limit_reached"], limited_files > 0);
        }
        let stdout = String::from_utf8_lossy(&result.stdout);
        assert_eq!(stdout.contains("Note: --reads"), limited_files > 0);
        if limited_files > 0 {
            assert!(stdout.contains("left EOF unverified for 2 FASTQ file(s)"));
        }
    }
}

#[test]
fn tail_records_are_checked_by_default_but_not_with_a_reads_limit() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("samples");
    let cdna_dir = root.join("SampleA/cDNA");
    write_library(
        &cdna_dir,
        vec![("S1_L001_R1_001.fq", sequences(0, 20, true), false, 'I')],
    );
    write_library(
        &root.join("SampleA/oligo"),
        vec![("S1_L001_R1_001.fq", sequences(0, 20, true), false, 'I')],
    );
    let broken = cdna_dir.join("S1_L001_R1_001.fq");
    let mut body = fs::read(&broken).unwrap();
    body.extend(b"@broken\nACGT\n+\n");
    fs::write(&broken, body).unwrap();
    let output = dir.path().join("report.json");
    let mut base = base_args(&root, &output);
    base.extend([
        "--cdna-layout".into(),
        "dark".into(),
        "--oligo-layout".into(),
        "dark".into(),
    ]);
    assert!(!run(&base).status.success());
    assert!(!output.exists());
    let mut limited = base;
    limited.extend(["--reads".into(), "60".into()]);
    let result = run(&limited);
    assert!(result.status.success());
    assert!(
        String::from_utf8_lossy(&result.stdout).contains("left EOF unverified for 1 FASTQ file(s)")
    );
    let value = report(&output);
    assert_eq!(
        library(&value, "SampleA/cDNA")["files"][0]["record_limit_reached"],
        true
    );
    assert_eq!(
        library(&value, "SampleA/oligo")["files"][0]["input_fully_scanned"],
        true
    );
}

#[test]
fn sample_directory_discovery_follows_dnbc4tools_naming() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("samples");
    // Aliases from dnbc4tools_py, multiple lanes, and R2 files (not analysed).
    write_library(
        &root.join("SampleA/cdna"),
        vec![
            ("S1_L001_R1_001.fq", sequences(0, 24, false), false, 'I'),
            ("S1_L002_R1_001.fq.gz", sequences(24, 24, false), true, 'I'),
            ("S1_L001_R2_001.fq", sequences(0, 1, false), false, 'I'),
        ],
    );
    write_library(
        &root.join("SampleA/Oligo"),
        vec![
            ("S1_L001_R1_001.fq", sequences(0, 24, true), false, 'I'),
            ("S1_L001_R2_001.fq", sequences(0, 1, true), false, 'I'),
        ],
    );
    let output = dir.path().join("report.json");
    let result = run(&base_args(&root, &output));
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report = report(&output);
    let cdna_lib = library(&report, "SampleA/cDNA");
    let oligo_lib = library(&report, "SampleA/oligo");
    assert_eq!(cdna_lib["sample"], "SampleA");
    assert_eq!(cdna_lib["files"].as_array().unwrap().len(), 2);
    assert_eq!(cdna_lib["r2_files"].as_array().unwrap().len(), 1);
    assert_eq!(oligo_lib["files"].as_array().unwrap().len(), 1);
    assert!(report["pairs"][0]["expected_pair"].as_bool().unwrap());
    assert_eq!(report["pairs"][0]["shared_barcodes"], 24);

    // A single sample directory can be passed directly; a lone unlabelled
    // FASTQ is treated as R1.
    let single = dir.path().join("SingleSample");
    write_library(
        &single.join("cDNA"),
        vec![("all.fq", sequences(0, 24, true), false, 'I')],
    );
    write_library(
        &single.join("oligo"),
        vec![("all.fq", sequences(0, 24, true), false, 'I')],
    );
    let single_output = dir.path().join("single.json");
    assert!(run(&base_args(&single, &single_output)).status.success());

    let only_r2 = dir.path().join("only_r2");
    write_library(
        &only_r2.join("SampleA/cDNA"),
        vec![("S1_L001_R1_001.fq", sequences(0, 24, true), false, 'I')],
    );
    write_library(
        &only_r2.join("SampleA/oligo"),
        vec![("S1_L001_R2_001.fq", sequences(0, 24, true), false, 'I')],
    );
    let missing_r1 = run(&base_args(&only_r2, &dir.path().join("missing.json")));
    assert!(!missing_r1.status.success());
    assert!(String::from_utf8_lossy(&missing_r1.stderr).contains("no R1 FASTQ found"));

    let empty_root = dir.path().join("empty_root");
    fs::create_dir(&empty_root).unwrap();
    let no_samples = run(&base_args(&empty_root, &dir.path().join("no_samples.json")));
    assert!(!no_samples.status.success());
    assert!(String::from_utf8_lossy(&no_samples.stderr).contains("no sample directories under"));

    let duplicate_name = dir.path().join("duplicate_name");
    write_library(
        &duplicate_name.join("root1/SampleA/cDNA"),
        vec![("S1_L001_R1_001.fq", sequences(0, 24, true), false, 'I')],
    );
    write_library(
        &duplicate_name.join("root1/SampleA/oligo"),
        vec![("S1_L001_R1_001.fq", sequences(0, 24, true), false, 'I')],
    );
    write_library(
        &duplicate_name.join("root2/SampleA/cDNA"),
        vec![("S2_L001_R1_001.fq", sequences(40, 24, true), false, 'I')],
    );
    write_library(
        &duplicate_name.join("root2/SampleA/oligo"),
        vec![("S2_L001_R1_001.fq", sequences(40, 24, true), false, 'I')],
    );
    let duplicate_args: Vec<String> = vec![
        "--input".into(),
        duplicate_name.join("root1").display().to_string(),
        "--input".into(),
        duplicate_name.join("root2").display().to_string(),
        "--output".into(),
        dir.path().join("duplicate.json").display().to_string(),
    ];
    let duplicate = run(&duplicate_args);
    assert!(!duplicate.status.success());
    assert!(String::from_utf8_lossy(&duplicate.stderr).contains("duplicate sample name"));
}

#[test]
fn removed_parameters_are_rejected() {
    let dir = tempfile::tempdir().unwrap();
    for flag in [
        "--force",
        "--sampling",
        "--min-base-quality",
        "--top-barcodes",
        "--min-distinct-barcodes",
        "--max-records-per-file",
        "--seed",
        "--tsv",
        "--html",
    ] {
        let args = vec![
            flag.into(),
            "1".into(),
            "--output".into(),
            dir.path().join("unused.json").display().to_string(),
        ];
        assert!(!run(&args).status.success(), "{flag} should be rejected");
    }
}

#[cfg(unix)]
#[test]
fn symlinked_fastq_are_discovered_by_link_name() {
    use std::os::unix::fs::symlink;
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("samples");
    let raw = dir.path().join("raw");
    let cdna = root.join("SampleA/cDNA");
    let oligo = root.join("SampleA/oligo");
    for path in [&raw, &cdna, &oligo] {
        fs::create_dir_all(path).unwrap();
    }
    let seqs = sequences(0, 24, true);
    fastq(&raw.join("cdna_data.fq"), &seqs, false, 'I');
    fastq(&raw.join("cdna_part2.fq"), &seqs, false, 'I');
    fastq(&raw.join("oligo_data.fq"), &seqs, false, 'I');
    symlink(
        raw.join("cdna_data.fq"),
        cdna.join("E100062882_L01_9_1.fq.gz"),
    )
    .unwrap();
    symlink(
        raw.join("cdna_part2.fq"),
        cdna.join("E100062882_L01_9_2.fq.gz"),
    )
    .unwrap();
    symlink(
        raw.join("oligo_data.fq"),
        oligo.join("E100062882_L01_10_1.fq.gz"),
    )
    .unwrap();
    let output = dir.path().join("report.json");
    let result = run(&base_args(&root, &output));
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report = report(&output);
    let cdna_lib = library(&report, "SampleA/cDNA");
    assert_eq!(cdna_lib["files"].as_array().unwrap().len(), 1);
    assert_eq!(cdna_lib["r2_files"].as_array().unwrap().len(), 1);
    assert!(cdna_lib["files"][0]["path"]
        .as_str()
        .unwrap()
        .ends_with("raw/cdna_data.fq"));
    assert_eq!(report["pairs"][0]["shared_barcodes"], 24);
}

#[test]
fn parallel_scans_reproduce_the_serial_report() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("samples");
    // Three samples with uneven, multi-lane inputs to exercise the work queue.
    for (index, start) in [0usize, 60, 120].into_iter().enumerate() {
        let name = format!("Sample{}", index + 1);
        write_library(
            &root.join(&name).join("cDNA"),
            vec![
                ("L001_R1_001.fq", sequences(start, 30, false), false, 'I'),
                (
                    "L002_R1_001.fq.gz",
                    sequences(start + 30, 30, true),
                    true,
                    'I',
                ),
            ],
        );
        let mut oligo = sequences(start, 30, true);
        oligo.extend(sequences(start + 30, 30, true));
        write_library(
            &root.join(&name).join("oligo"),
            vec![("L001_R1_001.fq", oligo, false, 'I')],
        );
    }
    for (case, extra) in [("all", vec![]), ("limited", vec!["--reads", "50"])] {
        let serial = dir.path().join(format!("{case}-serial.json"));
        let parallel = dir.path().join(format!("{case}-parallel.json"));
        let mut serial_args = base_args(&root, &serial);
        serial_args.extend(["--threads".into(), "1".into()]);
        serial_args.extend(extra.iter().map(|value| (*value).into()));
        let mut parallel_args = base_args(&root, &parallel);
        parallel_args.extend(["--threads".into(), "4".into()]);
        parallel_args.extend(extra.iter().map(|value| (*value).into()));
        let serial_result = run(&serial_args);
        assert!(
            serial_result.status.success(),
            "{}",
            String::from_utf8_lossy(&serial_result.stderr)
        );
        let parallel_result = run(&parallel_args);
        assert!(
            parallel_result.status.success(),
            "{}",
            String::from_utf8_lossy(&parallel_result.stderr)
        );
        assert!(parallel_result.stderr.is_empty());
        assert!(String::from_utf8_lossy(&parallel_result.stdout).contains("(4 threads)"));
        let serial_value = report(&serial);
        let parallel_value = report(&parallel);
        assert_eq!(
            serial_value["timings"]["files"].as_array().unwrap().len(),
            9
        );
        assert!(
            serial_value["timings"]["scan_wall_seconds"]
                .as_f64()
                .unwrap()
                > 0.0
        );
        assert_eq!(
            without_timings(&serial_value),
            without_timings(&parallel_value),
            "{case}: parallel report differs from serial"
        );
        if case == "limited" {
            assert_eq!(
                library(&serial_value, "Sample1/cDNA")["files"][0]["input_fully_scanned"],
                false
            );
        }
        let default_report = dir.path().join(format!("{case}-default.json"));
        let mut default_args = base_args(&root, &default_report);
        default_args.extend(extra.iter().map(|value| (*value).into()));
        let default_result = run(&default_args);
        assert!(
            default_result.status.success(),
            "{}",
            String::from_utf8_lossy(&default_result.stderr)
        );
        assert_eq!(
            without_timings(&serial_value),
            without_timings(&report(&default_report)),
            "{case}: default-thread report differs from serial"
        );
    }
    let mut zero_args = base_args(&root, &dir.path().join("zero.json"));
    zero_args.extend(["--threads".into(), "0".into()]);
    let zero = run(&zero_args);
    assert!(!zero.status.success());
    assert!(String::from_utf8_lossy(&zero.stderr).contains("--threads must be at least 1"));
}

#[test]
fn weak_overlap_stays_unresolved_and_single_pair_is_never_confirmed() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let mut weak = sequences(0, 1, true);
    weak.extend(sequences(200, 119, true));
    for (sample, cdna, oligo) in [
        ("A", sequences(0, 120, false), weak),
        ("B", sequences(400, 120, false), sequences(600, 120, true)),
    ] {
        write_library(
            &root.join(sample).join("cDNA"),
            vec![("lane_R1.fq", cdna, false, 'I')],
        );
        write_library(
            &root.join(sample).join("oligo"),
            vec![("lane_R1.fq", oligo, false, 'I')],
        );
    }
    let output = root.join("report.json");
    let result = run(&base_args(root, &output));
    assert!(result.status.success());
    let value = report(&output);
    assert_eq!(
        value["results"][0]["status"],
        "insufficient_shared_barcodes"
    );
    assert_eq!(value["pairs"][0]["shared_barcodes"], 1);
    assert_eq!(value["pairs"][0]["sufficient_shared_barcode_count"], false);
    assert_eq!(sample_result(&value, "A")["assessment"], "unresolved");
    assert!(value["results"][0]["preferred_oligo"].is_null());
    assert!(value["results"][0]["preferred_pair_shared_barcodes"].is_null());
    assert!(value["results"][0]["preferred_pair_count_cosine"].is_null());
    assert!(value["results"][0]["preferred_pair_baseline"].is_null());
    assert_eq!(value["results"][0]["count_cosine_leader"], "A/oligo");
    assert!(value["results"][0]["count_cosine_leader_baseline"].is_object());
    // Even a perfect full-depth overlap cannot establish identity without alternatives.
    fastq(
        &root.join("A/oligo/lane_R1.fq"),
        &sequences(0, 120, true),
        false,
        'I',
    );
    let result = run(&base_args(&root.join("A"), &output));
    assert!(result.status.success());
    let value = report(&output);
    assert_eq!(value["pairs"][0]["barcode_jaccard"], 1.0);
    assert_eq!(value["results"][0]["status"], "single_candidate_unresolved");
    assert!(value["results"][0]["preferred_oligo"].is_null());
}

#[test]
fn saturated_sets_expose_abundance_evidence_and_tie_aware_tops() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    for sample in ["A", "B"] {
        for (role, dark) in [("cDNA", false), ("oligo", true)] {
            let mut seqs = sequences(0, 240, dark);
            let abundant = if sample == "A" { 0 } else { 120 };
            // fastq() writes each item 3 times: high=30, low=3 reads.
            for _ in 0..9 {
                seqs.extend(sequences(abundant, 120, dark));
            }
            write_library(
                &root.join(sample).join(role),
                vec![("lane_R1.fq.gz", seqs, true, 'I')],
            );
        }
    }
    let serial_path = root.join("serial.json");
    let parallel_path = root.join("parallel.json");
    let mut args = base_args(root, &serial_path);
    args.extend(["--threads".into(), "1".into()]);
    assert!(run(&args).status.success());
    let mut args = base_args(root, &parallel_path);
    args.extend(["--threads".into(), "4".into()]);
    assert!(run(&args).status.success());
    let value = report(&serial_path);
    assert_eq!(
        without_timings(&value),
        without_timings(&report(&parallel_path))
    );
    let own = &value["pairs"][0];
    let wrong = &value["pairs"][1];
    assert_eq!(own["barcode_jaccard"], 1.0);
    assert_eq!(wrong["barcode_jaccard"], 1.0);
    assert!(own["top_barcode_jaccard"].as_f64().unwrap() > 0.9);
    assert_eq!(own["log_count_cosine"], 1.0);
    assert!(own["count_cosine"].as_f64().unwrap() > wrong["count_cosine"].as_f64().unwrap());
    assert_eq!(own["abundance_overlaps"][0]["cdna_barcodes"], 120);
    assert_eq!(own["abundance_overlaps"][0]["overlap"], 1.0);
    assert_eq!(wrong["abundance_overlaps"][0]["overlap"], 0.0);
    assert_eq!(wrong["abundance_overlaps"][1]["overlap"], 1.0);
    assert_eq!(value["results"][0]["ranking_basis"], "abundance_only");
    assert_eq!(
        sample_result(&value, "A")["assessment"],
        "expected_pair_supported"
    );
    assert!(
        library(&value, "A/cDNA")["count_effective_barcodes"]
            .as_f64()
            .unwrap()
            < 240.0
    );
    let single_path = root.join("single.json");
    let result = run(&base_args(&root.join("A"), &single_path));
    assert!(result.status.success());
    let single = report(&single_path);
    assert_eq!(single["results"][0]["ranking_basis"], "descriptive_only");
    assert_eq!(
        single["results"][0]["status"],
        "single_candidate_unresolved"
    );
    assert_eq!(single["pairs"][0]["log_count_cosine"], 1.0);
    let tsv = fs::read_to_string(single_path.join("pairs.tsv")).unwrap();
    let row = tsv.lines().nth(1).unwrap();
    assert!(row.starts_with("A/cDNA\tA/oligo\ttrue\t"));
    assert!(row.ends_with("\tfalse\tsingle_candidate_unresolved"));
    let baseline = &single["results"][0]["expected_pair_baseline"];
    assert!(baseline["expected_shared_barcodes"].as_f64().unwrap() > 0.0);
    assert!(baseline["fold_enrichment"].as_f64().unwrap() > 1000.0);
    assert!(baseline["z_score"].as_f64().unwrap() > 100.0);
}

#[test]
fn coverage_disagreement_is_reported_without_vetoing_abundance() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    for (sample, cdna, oligo) in [
        ("A", sequences(0, 120, false), sequences(0, 100, true)),
        ("B", sequences(1000, 120, false), sequences(0, 1000, true)),
    ] {
        write_library(
            &root.join(sample).join("cDNA"),
            vec![("lane_R1.fq", cdna, false, 'I')],
        );
        write_library(
            &root.join(sample).join("oligo"),
            vec![("lane_R1.fq.gz", oligo, true, 'I')],
        );
    }
    let output = root.join("out");
    let args = base_args(root, &output);
    let result = run(&args);
    assert!(result.status.success());
    assert!(result.stderr.is_empty());
    let stdout = String::from_utf8_lossy(&result.stdout);
    assert!(stdout.contains("read_coverage_disagrees_with_count_cosine"));
    assert!(stdout.contains("Output:"));
    let value = report(&output);
    let res = &value["results"][0];
    assert_eq!(res["status"], "cosine_preferred_unvalidated");
    assert_eq!(res["preferred_oligo"], "A/oligo");
    assert_eq!(res["diagnostics"]["log_cosine_agrees"], true);
    assert!(res["count_cosine_ratio"].as_f64().unwrap() > 1.0);
    assert_eq!(res["diagnostics"]["coverage_agrees"], false);
    assert_eq!(res["diagnostics"]["overlap_agrees"], true);
    assert_eq!(
        res["diagnostics"]["warnings"][0],
        "read_coverage_disagrees_with_count_cosine"
    );
    let tsv_text = fs::read_to_string(output.join("pairs.tsv")).unwrap();
    let tsv_lines: Vec<&str> = tsv_text.lines().collect();
    assert_eq!(tsv_lines.len(), 5);
    assert!(tsv_lines[0].starts_with("cDNA\toligo\texpected_pair\t"));
}

#[test]
fn output_dir_validation_preserves_existing_files_and_rejects_invalid_targets() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    write_library(
        &root.join("SampleA/cDNA"),
        vec![("S1_L001_R1_001.fq", sequences(0, 24, true), false, 'I')],
    );
    write_library(
        &root.join("SampleA/oligo"),
        vec![("S1_L001_R1_001.fq", sequences(0, 24, true), false, 'I')],
    );

    let existing_file = root.join("existing_file");
    fs::write(&existing_file, "preserve file").unwrap();
    let file_out = run(&base_args(root, &existing_file));
    assert!(!file_out.status.success());
    assert!(String::from_utf8_lossy(&file_out.stderr).contains("not a directory"));
    assert_eq!(fs::read_to_string(&existing_file).unwrap(), "preserve file");

    let out_dir = root.join("out_with_subdir");
    fs::create_dir_all(out_dir.join("pairs.tsv")).unwrap();
    let existing_json = out_dir.join("report.json");
    fs::write(&existing_json, "preserve me").unwrap();
    let dir_res = run(&base_args(root, &out_dir));
    assert!(!dir_res.status.success());
    assert!(String::from_utf8_lossy(&dir_res.stderr).contains("existing directory"));
    assert_eq!(fs::read_to_string(&existing_json).unwrap(), "preserve me");

    let nested_dir = root.join("nested/results");
    let nested_res = run(&base_args(root, &nested_dir));
    assert!(
        nested_res.status.success(),
        "{}",
        String::from_utf8_lossy(&nested_res.stderr)
    );
    assert!(nested_dir.join("report.json").is_file());
    assert!(nested_dir.join("pairs.tsv").is_file());
    assert!(nested_dir.join("report.html").is_file());

    let backup_dir = nested_dir.join(".library-pair-check-publish");
    fs::create_dir(&backup_dir).unwrap();
    fs::write(backup_dir.join("report.json"), "report to recover").unwrap();
    let published = fs::read(nested_dir.join("report.json")).unwrap();
    let reserved = run(&base_args(root, &nested_dir));
    assert!(!reserved.status.success());
    assert!(String::from_utf8_lossy(&reserved.stderr).contains("cannot reserve report directory"));
    assert!(!String::from_utf8_lossy(&reserved.stdout).contains("[Progress] Scanning"));
    assert_eq!(fs::read(nested_dir.join("report.json")).unwrap(), published);
    assert_eq!(
        fs::read_to_string(backup_dir.join("report.json")).unwrap(),
        "report to recover"
    );
}

#[cfg(unix)]
#[test]
fn published_reports_respect_umask() {
    use std::os::unix::fs::PermissionsExt;

    let dir = tempfile::tempdir().unwrap();
    let sample = dir.path().join("SampleA");
    for role in ["cDNA", "oligo"] {
        write_library(
            &sample.join(role),
            vec![("lane_R1.fq", sequences(0, 120, true), false, 'I')],
        );
    }
    let output = dir.path().join("out");
    for (mask, mode) in [("022", 0o644), ("027", 0o640), ("077", 0o600)] {
        let result = Command::new("sh")
            .args([
                "-c",
                "umask \"$1\" && shift && exec \"$@\"",
                "report-test",
                mask,
                env!("CARGO_BIN_EXE_library-pair-check"),
            ])
            .args(base_args(&sample, &output))
            .output()
            .unwrap();
        assert!(result.status.success(), "{:?}", result.stderr);
        for filename in ["report.json", "pairs.tsv", "report.html"] {
            let permissions = fs::metadata(output.join(filename)).unwrap().permissions();
            assert_eq!(
                permissions.mode() & 0o777,
                mode,
                "{filename} with umask {mask}"
            );
        }
    }
}

#[test]
fn terminal_summary_aligns_chinese_and_ascii_sample_names() {
    use unicode_width::UnicodeWidthStr;

    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("samples");
    for (name, start) in [("样本乙", 0), ("Ascii", 120)] {
        for role in ["cDNA", "oligo"] {
            write_library(
                &root.join(name).join(role),
                vec![("lane_R1.fq", sequences(start, 120, true), false, 'I')],
            );
        }
    }
    let result = run(&base_args(&root, &dir.path().join("out")));
    assert!(result.status.success(), "{:?}", result.stderr);
    let stdout = String::from_utf8_lossy(&result.stdout);
    let header = stdout
        .lines()
        .find(|line| line.starts_with("Sample "))
        .unwrap();
    let assessment_column = header.find("Assessment").unwrap();
    let expected_column = header.find("Expected").unwrap();
    for name in ["样本乙", "Ascii"] {
        let row = stdout.lines().find(|line| line.starts_with(name)).unwrap();
        let (before_assessment, after_assessment) = row.split_once("OK").unwrap();
        assert_eq!(before_assessment.width(), assessment_column);
        let (before_expected, _) = after_assessment.split_once(name).unwrap();
        assert_eq!(
            before_assessment.width() + 2 + before_expected.width(),
            expected_column
        );
    }
}

#[test]
fn c6_checks_pooled_libraries_using_the_selected_mate_and_all_three_segments() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("pools");
    let first = include_str!("../assets/c6_barcode_segment_1.txt")
        .lines()
        .next()
        .unwrap();
    let second = include_str!("../assets/c6_barcode_segment_2.txt")
        .lines()
        .next()
        .unwrap();
    let thirds: Vec<_> = include_str!("../assets/c6_barcode_segment_3.txt")
        .lines()
        .collect();

    // Both pools share the first two segments. Only the third distinguishes
    // their fingerprints. The two roles also use different dark-cycle modes.
    for (pool, cdna_start, oligo_start) in [("PoolA", 0, 120), ("PoolB", 120, 0)] {
        for (role, start) in [("cDNA", cdna_start), ("oligo", oligo_start)] {
            let sequences = thirds[start..start + 120]
                .iter()
                .map(|third| {
                    if role == "cDNA" {
                        format!("{first}AAA{second}AAA{third}")
                    } else {
                        format!("{first}{second}{third}")
                    }
                })
                .collect();
            write_library(
                &root.join(pool).join(role),
                vec![("lane_R2.fq.gz", sequences, true, 'I')],
            );
        }
    }

    let output = dir.path().join("report.json");
    let mut args = base_args(&root, &output);
    args.extend(["--chemistry".into(), "c6".into()]);
    let result = run(&args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let value = report(&output);
    assert_eq!(value["chemistry"], "c6");
    assert_eq!(value["read_order"], "r2r1");
    assert_eq!(value["whitelist_segments"], 384);
    assert_eq!(value["summary"]["suspected_cross_sample_pairing"], 2);
    assert_eq!(
        sample_result(&value, "PoolA")["preferred_oligo"],
        "PoolB/oligo"
    );
    assert_eq!(
        sample_result(&value, "PoolB")["preferred_oligo"],
        "PoolA/oligo"
    );
    let cdna = library(&value, "PoolA/cDNA");
    assert_eq!(cdna["files"][0]["layout"], "standard");
    assert_eq!(cdna["files"][0]["valid_records"], 360);
    assert_eq!(library(&value, "PoolA/oligo")["files"][0]["layout"], "dark");
    assert_eq!(value["pairs"][0]["shared_barcodes"], 0);
    assert_eq!(value["pairs"][1]["shared_barcodes"], 120);
    assert!(value["pairs"][1]["random_baseline"].is_null());
    assert!(cdna["files"][0]["path"]
        .as_str()
        .unwrap()
        .ends_with("lane_R2.fq.gz"));
    let stdout = String::from_utf8_lossy(&result.stdout);
    assert!(stdout.contains("Summary: 2 pool(s) (0 ok, 2 suspected mismatch, 0 unresolved, 0 expected candidate missing) [C6 R2->R1]"));
    assert!(stdout
        .lines()
        .any(|line| line.starts_with("Pool ") && line.contains("Assessment")));
    assert!(stdout.contains("(C6, physical R2)"));

    for pool in ["PoolA", "PoolB"] {
        for role in ["cDNA", "oligo"] {
            let folder = root.join(pool).join(role);
            fs::rename(folder.join("lane_R2.fq.gz"), folder.join("lane_R1.fq.gz")).unwrap();
        }
    }
    let result = run(&args);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("no R2 FASTQ"));
    args.extend(["--read-order".into(), "R1R2".into()]);
    let result = run(&args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let legacy = report(&output);
    assert_eq!(legacy["read_order"], "r1r2");
    assert_eq!(legacy["pairs"], value["pairs"]);
    assert_eq!(legacy["results"], value["results"]);

    let pool_a = root.join("PoolA/oligo/lane_R1.fq.gz");
    let pool_b = root.join("PoolB/oligo/lane_R1.fq.gz");
    let staging = dir.path().join("oligo.fq.gz");
    fs::rename(&pool_a, &staging).unwrap();
    fs::rename(&pool_b, &pool_a).unwrap();
    fs::rename(&staging, &pool_b).unwrap();
    let result = run(&args);
    assert!(result.status.success());
    let restored = report(&output);
    assert_eq!(restored["summary"]["expected_pair_supported"], 2);
    assert_eq!(restored["summary"]["suspected_cross_sample_pairing"], 0);
}

#[test]
fn html_report_and_shared_target_topology_work_cleanly() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    // Both SampleA and SampleB cDNA match SampleB/oligo (shared target / duplicate oligo).
    write_library(
        &root.join("SampleA/cDNA"),
        vec![("S1_L001_R1_001.fq", sequences(200, 120, false), false, 'I')],
    );
    write_library(
        &root.join("SampleA/oligo"),
        vec![("S1_L001_R1_001.fq", sequences(0, 120, true), false, 'I')],
    );
    write_library(
        &root.join("SampleB/cDNA"),
        vec![("S2_L001_R1_001.fq", sequences(200, 120, false), false, 'I')],
    );
    write_library(
        &root.join("SampleB/oligo"),
        vec![("S2_L001_R1_001.fq", sequences(200, 120, true), false, 'I')],
    );

    let output = root.join("out");
    let res = run(&base_args(root, &output));
    assert!(res.status.success());
    assert!(res.stderr.is_empty());
    let stdout = String::from_utf8_lossy(&res.stdout);
    assert!(stdout.contains("Output:"));
    assert!(stdout.contains("shared_target_with=SampleB"));
    assert!(stdout.contains("shared_target_with=SampleA"));

    let value = report(&output);
    assert_eq!(
        sample_result(&value, "SampleA")["shared_preferred_oligo_with"][0],
        "SampleB"
    );
    assert_eq!(
        sample_result(&value, "SampleB")["shared_preferred_oligo_with"][0],
        "SampleA"
    );
    assert!(sample_result(&value, "SampleA")["mutual_swap_with"].is_null());

    let html = fs::read_to_string(output.join("report.html")).unwrap();
    assert!(html.contains("<html"));
    assert!(html.contains("SampleA"));
    assert!(html.contains("SampleB"));
    assert!(html.contains("Pairwise Matrix Heatmap"));
    assert!(html.contains("top_10k_jaccard"));
    assert!(html.contains("cbMin"));
    assert!(html.contains("cbMax"));
    assert!(html.contains("Auto (Adaptive)"));
    assert!(!html.contains("ui-monospace"));
    assert!(!html.contains("Menlo"));
}
