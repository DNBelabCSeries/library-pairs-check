mod barcode;
mod compare;
mod fastq;
mod input;
mod profile;

use anyhow::{bail, Context, Result};
use barcode::Layout;
use clap::Parser;
use compare::{Pair, RandomBaseline};
use input::{discover, library_name, CDNA_ROLE, OLIGO_ROLE};
use profile::{
    auto_threads, build_all, FileTiming, LibrarySpec, Profile, Settings, MIN_DISTINCT_BARCODES,
};
use serde::Serialize;
use std::collections::{BTreeMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Parser)]
#[command(
    version,
    about = "Check DNBelab C4 cDNA/oligo pairing across sample directories (R1 only). Rankings do not prove sample identity."
)]
struct Args {
    /// Root of sample directories, or one sample directory; repeat for multiple roots.
    /// Each sample directory follows dnbc4tools_py: cDNA/ and oligo/ subfolders of FASTQ files.
    #[arg(long = "input", value_name = "DIR", required = true, action = clap::ArgAction::Append)]
    inputs: Vec<PathBuf>,
    #[arg(long, value_enum, default_value = "auto")]
    cdna_layout: Layout,
    #[arg(long, value_enum, default_value = "auto")]
    oligo_layout: Layout,
    /// Analyse all R1 reads (default), or only the first N reads of each FASTQ file; 0 = all.
    #[arg(long, value_name = "N", default_value_t = 0)]
    reads: usize,
    /// FASTQ files scanned concurrently; default = min(CPU cores, files, 8).
    /// Higher values multiply memory used by per-file count tables.
    #[arg(long, value_name = "N")]
    threads: Option<usize>,
    /// Minimum reads supporting a full barcode within each library.
    #[arg(long, default_value_t=3, value_parser=clap::value_parser!(u64).range(1..))]
    min_support: u64,
    /// JSON output; an existing file is overwritten atomically.
    #[arg(long)]
    output: PathBuf,
    /// Optional TSV file for the full N x N pair metrics matrix (overwritten atomically).
    #[arg(long, value_name = "PATH")]
    tsv: Option<PathBuf>,
}

/// Wall-clock breakdown. Values are diagnostics only and are excluded from
/// cross-run report comparisons.
#[derive(Serialize)]
struct Timings {
    total_seconds: f64,
    discover_seconds: f64,
    scan_wall_seconds: f64,
    merge_seconds: f64,
    compare_seconds: f64,
    rank_seconds: f64,
    threads: usize,
    scanned_records: u64,
    records_per_second: f64,
    files: Vec<FileTiming>,
}

#[derive(Serialize)]
struct Summary {
    total_samples: usize,
    expected_pair_supported: usize,
    suspected_cross_sample_pairing: usize,
    unresolved: usize,
    expected_candidate_missing: usize,
}

#[derive(Serialize)]
struct Diagnostics {
    log_cosine_agrees: Option<bool>,
    overlap_agrees: Option<bool>,
    coverage_agrees: Option<bool>,
    log_count_cosine_margin: Option<f64>,
    coverage_margin: Option<f64>,
    warnings: Vec<&'static str>,
}

/// Consolidated per-sample pairing result and ranking details.
#[derive(Serialize)]
struct SampleResult {
    sample: String,
    cdna: String,
    expected_oligo: String,
    preferred_oligo: Option<String>,
    status: &'static str,
    assessment: &'static str,
    count_cosine_margin: Option<f64>,
    count_cosine_ratio: Option<f64>,
    expected_pair_shared_barcodes: Option<usize>,
    expected_pair_count_cosine: Option<f64>,
    preferred_pair_shared_barcodes: Option<usize>,
    preferred_pair_count_cosine: Option<f64>,
    best_cross_sample_oligo: Option<String>,
    best_cross_sample_shared_barcodes: Option<usize>,
    diagnostics: Diagnostics,
    expected_pair_baseline: Option<RandomBaseline>,
    preferred_pair_baseline: Option<RandomBaseline>,
    count_cosine_leader: Option<String>,
    count_cosine_leader_baseline: Option<RandomBaseline>,
    eligible_candidates: Vec<String>,
    metric_leaders: BTreeMap<&'static str, Vec<String>>,
    informative_metrics: Vec<&'static str>,
    ranking_basis: &'static str,
}

#[derive(Serialize)]
struct Report {
    schema_version: u32,
    tool_version: &'static str,
    method: &'static str,
    whitelist_segments: usize,
    summary: Summary,
    results: Vec<SampleResult>,
    libraries: Vec<Profile>,
    pairs: Vec<Pair>,
    timings: Timings,
    settings: Settings,
    limitations: Vec<&'static str>,
}

fn same_existing_file(a: &Path, b: &Path) -> Result<bool> {
    if !a.exists() || !b.exists() {
        return Ok(false);
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let meta_a = std::fs::metadata(a)?;
        let meta_b = std::fs::metadata(b)?;
        Ok(meta_a.dev() == meta_b.dev() && meta_a.ino() == meta_b.ino())
    }
    #[cfg(not(unix))]
    {
        Ok(a.canonicalize()? == b.canonicalize()?)
    }
}

fn validate_output_path<'a>(
    path: &'a Path,
    label: &str,
    input_files: &HashSet<PathBuf>,
) -> Result<&'a Path> {
    if path
        .as_os_str()
        .as_encoded_bytes()
        .last()
        .is_some_and(|&last| last.is_ascii() && std::path::is_separator(char::from(last)))
    {
        bail!(
            "{label} path must not end with a directory separator: {}",
            path.display()
        );
    }
    if path.is_dir() {
        bail!("{label} path is an existing directory: {}", path.display());
    }
    if path.file_name().is_none() {
        bail!("{label} path has no file name: {}", path.display());
    }
    if path.exists() {
        let canonical = path.canonicalize()?;
        if input_files.contains(&canonical) {
            bail!("{label} must not replace an input FASTQ");
        }
        for input in input_files {
            if same_existing_file(path, input)? {
                bail!("{label} must not replace an input FASTQ");
            }
        }
    }
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if !parent.is_dir() {
        bail!(
            "{label} parent directory does not exist: {}",
            parent.display()
        );
    }
    Ok(parent)
}

fn paths_conflict(
    out_path: &Path,
    out_parent: &Path,
    tsv_path: &Path,
    tsv_parent: &Path,
) -> Result<bool> {
    if same_existing_file(out_path, tsv_path)? {
        return Ok(true);
    }
    if out_parent.canonicalize()? != tsv_parent.canonicalize()? {
        return Ok(false);
    }
    let out_name = out_path.file_name().expect("validated output path");
    let tsv_name = tsv_path.file_name().expect("validated TSV path");
    if out_name == tsv_name {
        return Ok(true);
    }

    // Let the destination filesystem resolve the actual names, including
    // Unicode equivalence. Probe in a private sibling directory.
    let probe = tempfile::tempdir_in(out_parent)?;
    let probe_output = probe.path().join(out_name);
    let probe_tsv = probe.path().join(tsv_name);
    std::fs::File::create_new(&probe_output)?;
    same_existing_file(&probe_output, &probe_tsv)
}

fn prepare_tsv(parent: &Path, pairs: &[Pair]) -> Result<tempfile::NamedTempFile> {
    let mut output = tempfile::NamedTempFile::new_in(parent)?;
    writeln!(
        output,
        "cDNA\toligo\texpected_pair\tshared_barcodes\tcDNA_read_coverage\tbarcode_jaccard\tcount_cosine\tlog_count_cosine\tenough_barcodes\texpected_random_shared\tfold_enrichment\tz_score"
    )?;
    for pair in pairs {
        let display = |v: Option<f64>| v.map(|n| format!("{n:.6}")).unwrap_or_else(|| "NA".into());
        let (exp_rand, fold_enr, z_sc) = match &pair.random_baseline {
            Some(b) => (
                format!("{:.2}", b.expected_shared_barcodes),
                b.fold_enrichment
                    .map(|v| format!("{v:.2}"))
                    .unwrap_or_else(|| "NA".into()),
                b.z_score
                    .map(|v| format!("{v:.2}"))
                    .unwrap_or_else(|| "NA".into()),
            ),
            None => ("NA".into(), "NA".into(), "NA".into()),
        };
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            pair.cdna,
            pair.oligo,
            pair.expected_pair,
            pair.shared_barcodes,
            display(pair.cdna_read_coverage),
            display(pair.barcode_jaccard),
            display(pair.count_cosine),
            display(pair.log_count_cosine),
            pair.sufficient_barcode_count,
            exp_rand,
            fold_enr,
            z_sc,
        )?;
    }
    output.flush()?;
    output.as_file().sync_all()?;
    Ok(output)
}

fn short_oligo(name: &str) -> &str {
    name.strip_suffix("/oligo").unwrap_or(name)
}

fn assessment_label(assessment: &str) -> &'static str {
    match assessment {
        "expected_pair_supported" => "OK",
        "suspected_cross_sample_pairing" => "SUSPECTED_MISMATCH",
        "expected_candidate_missing" => "MISSING",
        _ => "UNRESOLVED",
    }
}

fn format_warnings(result: &SampleResult) -> String {
    let mut parts = Vec::new();
    if result.status != "cosine_preferred_unvalidated" {
        if result.status == "single_candidate_unresolved" {
            if let Some(b) = &result.expected_pair_baseline {
                let fold = b
                    .fold_enrichment
                    .map(|v| format!("{v:.1}x"))
                    .unwrap_or_else(|| "NA".into());
                let z = b
                    .z_score
                    .map(|v| format!("{v:.1}"))
                    .unwrap_or_else(|| "NA".into());
                parts.push(format!(
                    "single_candidate_unresolved (exp={:.1}, fold={}, z={})",
                    b.expected_shared_barcodes, fold, z
                ));
            } else {
                parts.push(result.status.to_owned());
            }
        } else {
            parts.push(result.status.to_owned());
        }
    }
    for warning in &result.diagnostics.warnings {
        parts.push((*warning).to_owned());
    }
    if parts.is_empty() {
        "-".to_owned()
    } else {
        parts.join(", ")
    }
}

fn print_summary_table(report: &Report, output_path: &Path, tsv_path: Option<&Path>) {
    if report.settings.reads_per_file > 0 {
        println!(
            "Note: sampled first {} reads per file (order-sensitive; unread tails not validated).",
            report.settings.reads_per_file
        );
    }
    let headers = [
        "Sample",
        "Assessment",
        "Expected",
        "Preferred",
        "Cosine",
        "Ratio",
        "Warnings",
    ];
    let rows: Vec<[String; 7]> = report
        .results
        .iter()
        .map(|r| {
            let preferred = r.preferred_oligo.as_deref().map(short_oligo).unwrap_or("-");
            let cosine = r
                .preferred_pair_count_cosine
                .or(r.expected_pair_count_cosine)
                .map(|v| format!("{v:.3}"))
                .unwrap_or_else(|| "-".into());
            let ratio = r
                .count_cosine_ratio
                .map(|v| format!("{v:.1}x"))
                .unwrap_or_else(|| "-".into());
            [
                r.sample.clone(),
                assessment_label(r.assessment).to_owned(),
                short_oligo(&r.expected_oligo).to_owned(),
                preferred.to_owned(),
                cosine,
                ratio,
                format_warnings(r),
            ]
        })
        .collect();

    let mut widths = headers.map(|h| h.len());
    for row in &rows {
        for (i, cell) in row.iter().enumerate() {
            widths[i] = widths[i].max(cell.len());
        }
    }

    let format_row = |cells: [&str; 7]| -> String {
        let mut line = String::new();
        for i in 0..6 {
            line.push_str(&format!("{:<width$}  ", cells[i], width = widths[i]));
        }
        line.push_str(cells[6]);
        line
    };

    println!("{}", format_row(headers));
    for row in &rows {
        println!(
            "{}",
            format_row([&row[0], &row[1], &row[2], &row[3], &row[4], &row[5], &row[6]])
        );
    }
    println!();
    println!(
        "Summary: {} sample(s) ({} ok, {} suspected mismatch, {} unresolved) | {:.2}M reads in {:.2}s ({} threads)",
        report.summary.total_samples,
        report.summary.expected_pair_supported,
        report.summary.suspected_cross_sample_pairing,
        report.summary.unresolved + report.summary.expected_candidate_missing,
        report.timings.scanned_records as f64 / 1e6,
        report.timings.total_seconds,
        report.timings.threads,
    );
    println!("Report:  {}", output_path.display());
    if let Some(tsv) = tsv_path {
        println!("TSV:     {}", tsv.display());
    }
}

fn run(args: Args) -> Result<()> {
    let run_started = Instant::now();
    let discover_started = Instant::now();
    let samples = discover(&args.inputs)?;
    let discover_seconds = discover_started.elapsed().as_secs_f64();
    let input_files: HashSet<PathBuf> = samples
        .iter()
        .flat_map(|s| {
            s.cdna
                .r1
                .iter()
                .chain(&s.cdna.r2)
                .chain(&s.oligo.r1)
                .chain(&s.oligo.r2)
        })
        .cloned()
        .collect();
    let out_parent = validate_output_path(&args.output, "output", &input_files)?;
    let tsv_parent = match &args.tsv {
        Some(tsv_path) => {
            let parent = validate_output_path(tsv_path, "tsv", &input_files)?;
            if paths_conflict(&args.output, out_parent, tsv_path, parent)? {
                bail!("--tsv must not point to the same path as --output");
            }
            Some(parent)
        }
        None => None,
    };
    let settings = Settings {
        reads_per_file: args.reads,
        min_support: args.min_support,
    };
    let white = barcode::whitelist()?;
    let mut libraries = Vec::with_capacity(samples.len() * 2);
    for sample in &samples {
        libraries.push(LibrarySpec {
            name: library_name(&sample.name, CDNA_ROLE),
            sample: sample.name.clone(),
            role: CDNA_ROLE,
            directory: sample.cdna.directory.clone(),
            paths: sample.cdna.r1.clone(),
            r2_files: sample.cdna.r2.clone(),
            layout: args.cdna_layout,
        });
        libraries.push(LibrarySpec {
            name: library_name(&sample.name, OLIGO_ROLE),
            sample: sample.name.clone(),
            role: OLIGO_ROLE,
            directory: sample.oligo.directory.clone(),
            paths: sample.oligo.r1.clone(),
            r2_files: sample.oligo.r2.clone(),
            layout: args.oligo_layout,
        });
    }
    let file_count: usize = libraries.iter().map(|library| library.paths.len()).sum();
    let requested = args.threads.unwrap_or_else(|| auto_threads(file_count));
    if requested == 0 {
        bail!("--threads must be at least 1");
    }
    let threads = requested.min(file_count.max(1));
    let (profiles, build) = build_all(libraries, settings, &white, threads)?;
    let cdna_indices: Vec<usize> = profiles
        .iter()
        .enumerate()
        .filter(|(_, p)| p.role == CDNA_ROLE)
        .map(|(i, _)| i)
        .collect();
    let oligo_indices: Vec<usize> = profiles
        .iter()
        .enumerate()
        .filter(|(_, p)| p.role == OLIGO_ROLE)
        .map(|(i, _)| i)
        .collect();
    let compare_started = Instant::now();
    let mut pairs = Vec::with_capacity(cdna_indices.len() * oligo_indices.len());
    for &ci in &cdna_indices {
        let c = &profiles[ci];
        for &oi in &oligo_indices {
            pairs.push(compare::compare(c, &profiles[oi], MIN_DISTINCT_BARCODES));
        }
    }
    let compare_seconds = compare_started.elapsed().as_secs_f64();
    let rank_started = Instant::now();
    // Pairs are row-major: rank only the current cDNA row, not the full matrix.
    let row = |index: usize| &pairs[index * oligo_indices.len()..(index + 1) * oligo_indices.len()];
    let results: Vec<SampleResult> = cdna_indices
        .iter()
        .enumerate()
        .map(|(index, &ci)| {
            let c = &profiles[ci];
            let candidates = row(index);
            let ranking = compare::rank(&c.name, &c.sample, candidates);
            let expected = library_name(&c.sample, OLIGO_ROLE);
            let expected_pair = candidates
                .iter()
                .find(|p| p.cdna == c.name && p.oligo == expected);
            let preferred_pair = ranking
                .preferred_candidate
                .as_deref()
                .and_then(|oligo_name| candidates.iter().find(|p| p.oligo == oligo_name));
            let leader_pair = ranking
                .count_cosine_leader
                .as_deref()
                .and_then(|oligo_name| candidates.iter().find(|p| p.oligo == oligo_name));
            let cross = candidates
                .iter()
                .filter(|p| {
                    p.cdna == c.name
                        && !p.expected_pair
                        && p.sufficient_barcode_count
                        && p.shared_barcodes > 0
                })
                .max_by(|a, b| {
                    a.shared_barcodes
                        .cmp(&b.shared_barcodes)
                        .then(b.oligo.cmp(&a.oligo))
                });
            SampleResult {
                sample: c.sample.clone(),
                cdna: c.name.clone(),
                expected_oligo: expected,
                preferred_oligo: ranking.preferred_candidate,
                status: ranking.status,
                assessment: ranking.expected_pair_assessment,
                count_cosine_margin: ranking.count_cosine_margin,
                count_cosine_ratio: ranking.count_cosine_ratio,
                expected_pair_shared_barcodes: expected_pair.map(|p| p.shared_barcodes),
                expected_pair_count_cosine: expected_pair.and_then(|p| p.count_cosine),
                preferred_pair_shared_barcodes: preferred_pair.map(|p| p.shared_barcodes),
                preferred_pair_count_cosine: preferred_pair.and_then(|p| p.count_cosine),
                best_cross_sample_oligo: cross.map(|p| p.oligo.clone()),
                best_cross_sample_shared_barcodes: cross.map(|p| p.shared_barcodes),
                diagnostics: Diagnostics {
                    log_cosine_agrees: ranking.log_cosine_agrees,
                    overlap_agrees: ranking.overlap_agrees,
                    coverage_agrees: ranking.coverage_agrees,
                    log_count_cosine_margin: ranking.log_count_cosine_margin,
                    coverage_margin: ranking.coverage_margin,
                    warnings: ranking.diagnostic_warnings,
                },
                expected_pair_baseline: expected_pair.and_then(|p| p.random_baseline),
                preferred_pair_baseline: preferred_pair.and_then(|p| p.random_baseline),
                count_cosine_leader: ranking.count_cosine_leader,
                count_cosine_leader_baseline: leader_pair.and_then(|p| p.random_baseline),
                eligible_candidates: ranking.eligible_candidates,
                metric_leaders: ranking.metric_leaders,
                informative_metrics: ranking.informative_metrics,
                ranking_basis: ranking.ranking_basis,
            }
        })
        .collect();
    let summary = Summary {
        total_samples: results.len(),
        expected_pair_supported: results
            .iter()
            .filter(|r| r.assessment == "expected_pair_supported")
            .count(),
        suspected_cross_sample_pairing: results
            .iter()
            .filter(|r| r.assessment == "suspected_cross_sample_pairing")
            .count(),
        unresolved: results
            .iter()
            .filter(|r| r.assessment == "unresolved")
            .count(),
        expected_candidate_missing: results
            .iter()
            .filter(|r| r.assessment == "expected_candidate_missing")
            .count(),
    };
    let rank_seconds = rank_started.elapsed().as_secs_f64();
    let scanned_records: u64 = profiles
        .iter()
        .flat_map(|library| &library.files)
        .map(|file| file.scanned_records)
        .sum();
    let timings = Timings {
        total_seconds: run_started.elapsed().as_secs_f64(),
        discover_seconds,
        scan_wall_seconds: build.scan_wall_seconds,
        merge_seconds: build.merge_seconds,
        compare_seconds,
        rank_seconds,
        threads,
        scanned_records,
        records_per_second: if build.scan_wall_seconds > 0.0 {
            scanned_records as f64 / build.scan_wall_seconds
        } else {
            0.0
        },
        files: build.files,
    };
    let report = Report {
        schema_version: 10,
        tool_version: env!("CARGO_PKG_VERSION"),
        method: "exact_whitelisted_CB1_CB2_v10_raw_cosine_decision",
        whitelist_segments: white.len(),
        summary,
        results,
        libraries: profiles,
        pairs,
        timings,
        settings,
        limitations: vec![
            "Raw count cosine selects the relative candidate; log1p-count cosine, Jaccard, and read coverage are diagnostics. No calibrated same-sample decision or p-value.",
            "Random uniform baseline assumes independent, uniform barcode selection from the 1536^2 combinations. It provides an explanatory null model for single-pair or technical evaluation, not a calibrated biological match probability.",
            "At least 100 shared supported barcodes are required before selecting a candidate; this quantity safeguard is not a calibrated match threshold.",
            "scan_wall_seconds includes merging and profile assembly; merge_seconds is an overlapping subset, not an additional stage.",
            "Raw and log1p-count cosine are correlated evidence, not independent validation; log cosine is not invariant to sequencing depth.",
            "Abundance tiers include all boundary ties; a flat count distribution has no high-abundance discrimination.",
            "Fully tied metrics do not distinguish candidates; ranking_basis and informative_metrics describe which metrics contribute.",
            "Only technical library compatibility can be assessed; donor identity is not established.",
            "Sample directory names only label the expected cDNA/oligo pair; they are not biological evidence.",
            "Whitelist barcodes are reused across experiments; high overlap alone is not proof.",
            "Coverage uses supported reads, not deduplicated molecules; PCR and depth can bias it.",
            "By default every R1 read is counted; --reads N stops after the first N reads per file, is order-sensitive, and leaves unread tails unvalidated.",
            "C4 standard/dark R1 only; v1HT non-dark, custom structures and C6 are unsupported.",
            "Fixed Q20 minimum at each barcode base, exact whitelist matching, fixed abundance tier cutoffs and a 100-barcode ranking floor are built in, not configurable.",
            "Exact whitelist matches only; no mismatch correction and no oligo-derived correction of cDNA.",
            "Only R1 FASTQ files are analysed; R2 files are listed but not validated as pairs.",
        ],
    };
    let mut output = tempfile::NamedTempFile::new_in(out_parent)?;
    serde_json::to_writer_pretty(&mut output, &report)?;
    writeln!(output)?;
    output.flush()?;
    output.as_file().sync_all()?;
    let tsv_output = match tsv_parent {
        Some(parent) => Some(prepare_tsv(parent, &report.pairs)?),
        None => None,
    };
    if let (Some(tsv_path), Some(tsv_tmp)) = (&args.tsv, tsv_output) {
        // Recheck the resolved target after publishing the TSV, before JSON
        // can replace it if the destination has different lookup rules.
        tsv_tmp
            .persist(tsv_path)
            .map_err(|error| error.error)
            .with_context(|| format!("could not publish TSV: {}", tsv_path.display()))?;
        if same_existing_file(&args.output, tsv_path)? {
            bail!("--tsv must not point to the same path as --output");
        }
    }
    output
        .persist(&args.output)
        .map_err(|error| error.error)
        .with_context(|| format!("could not publish JSON: {}", args.output.display()))?;
    print_summary_table(&report, &args.output, args.tsv.as_deref());
    Ok(())
}

fn main() {
    if let Err(error) = run(Args::parse()) {
        eprintln!("Error: {error:#}");
        std::process::exit(1);
    }
}
