mod barcode;
mod compare;
mod fastq;
mod html;
mod input;
mod profile;

use anyhow::{bail, Context, Result};
use barcode::{BarcodeRules, Chemistry, Layout};
use clap::Parser;
use compare::{Pair, RandomBaseline};
use input::{discover, library_name, ReadType, CDNA_ROLE, OLIGO_ROLE};
use profile::{
    auto_threads, build_all, FileTiming, LibrarySpec, Profile, ScanProgress, Settings,
    MIN_DISTINCT_BARCODES,
};
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::io::{self, BufWriter, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::time::{Duration, Instant};
use unicode_width::UnicodeWidthStr;

const REPORT_SCHEMA_VERSION: u32 = 11;
const REPORT_PUBLISH_DIR: &str = ".library-pair-check-publish";

#[derive(Parser)]
#[command(
    version,
    about = "Check DNBelab C4 or C6 cDNA/oligo pairing across library directories. Rankings do not prove sample identity."
)]
struct Args {
    /// Root of sample directories, or one sample directory; repeat for multiple roots.
    /// Each sample directory follows dnbc4tools_py: cDNA/ and oligo/ subfolders of FASTQ files.
    #[arg(long = "input", value_name = "DIR", required = true, action = clap::ArgAction::Append)]
    inputs: Vec<PathBuf>,
    /// C4 sample libraries or C6 pooled batch libraries.
    #[arg(long, value_enum, default_value = "c4")]
    chemistry: Chemistry,
    /// C6 physical-to-logical read order. Defaults to r2r1 for C6.
    #[arg(long, value_enum, ignore_case = true)]
    read_order: Option<ReadOrder>,
    #[arg(long, value_enum, default_value = "auto")]
    cdna_layout: Layout,
    #[arg(long, value_enum, default_value = "auto")]
    oligo_layout: Layout,
    /// Analyse up to the first N reads per FASTQ of the selected mate; 0 = all.
    #[arg(long, value_name = "N", default_value_t = 0)]
    reads: usize,
    /// FASTQ files scanned concurrently; default = min(CPU cores, files, 8).
    /// Higher values multiply memory used by per-file count tables.
    #[arg(long, value_name = "N")]
    threads: Option<usize>,
    /// Minimum reads supporting a full barcode within each library.
    #[arg(long, default_value_t=3, value_parser=clap::value_parser!(u64).range(1..))]
    min_support: u64,
    /// Output directory (created if missing); writes report.json, pairs.tsv, and report.html.
    #[arg(long, value_name = "DIR")]
    output: PathBuf,
}

#[derive(Clone, Copy, Serialize, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub(crate) enum ReadOrder {
    R1R2,
    R2R1,
}

/// Wall-clock breakdown. Values are diagnostics only and are excluded from
/// cross-run report comparisons.
#[derive(Serialize)]
pub(crate) struct Timings {
    pub total_seconds: f64,
    pub discover_seconds: f64,
    pub scan_wall_seconds: f64,
    pub merge_seconds: f64,
    pub compare_seconds: f64,
    pub rank_seconds: f64,
    pub threads: usize,
    pub scanned_records: u64,
    pub records_per_second: f64,
    pub files: Vec<FileTiming>,
}

#[derive(Serialize)]
pub(crate) struct Summary {
    pub total_samples: usize,
    pub expected_pair_supported: usize,
    pub suspected_cross_sample_pairing: usize,
    pub unresolved: usize,
    pub expected_candidate_missing: usize,
}

#[derive(Serialize)]
pub(crate) struct Diagnostics {
    pub log_cosine_agrees: Option<bool>,
    pub overlap_agrees: Option<bool>,
    pub coverage_agrees: Option<bool>,
    pub log_count_cosine_margin: Option<f64>,
    pub coverage_margin: Option<f64>,
    pub warnings: Vec<&'static str>,
}

/// Consolidated per-sample pairing result and ranking details.
#[derive(Serialize)]
pub(crate) struct SampleResult {
    pub sample: String,
    pub cdna: String,
    pub expected_oligo: String,
    pub preferred_oligo: Option<String>,
    pub status: &'static str,
    pub assessment: &'static str,
    pub count_cosine_margin: Option<f64>,
    pub count_cosine_ratio: Option<f64>,
    pub expected_pair_shared_barcodes: Option<usize>,
    pub expected_pair_count_cosine: Option<f64>,
    pub preferred_pair_shared_barcodes: Option<usize>,
    pub preferred_pair_count_cosine: Option<f64>,
    pub best_cross_sample_oligo: Option<String>,
    pub best_cross_sample_shared_barcodes: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mutual_swap_with: Option<String>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub shared_preferred_oligo_with: Vec<String>,
    pub diagnostics: Diagnostics,
    pub expected_pair_baseline: Option<RandomBaseline>,
    pub preferred_pair_baseline: Option<RandomBaseline>,
    pub count_cosine_leader: Option<String>,
    pub count_cosine_leader_baseline: Option<RandomBaseline>,
    pub eligible_candidates: Vec<String>,
    pub metric_leaders: BTreeMap<&'static str, Vec<String>>,
    pub informative_metrics: Vec<&'static str>,
    pub ranking_basis: &'static str,
}

#[derive(Serialize)]
pub(crate) struct Report {
    pub schema_version: u32,
    pub tool_version: &'static str,
    pub method: &'static str,
    pub whitelist_segments: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chemistry: Option<Chemistry>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub read_order: Option<ReadOrder>,
    pub summary: Summary,
    pub results: Vec<SampleResult>,
    pub libraries: Vec<Profile>,
    pub pairs: Vec<Pair>,
    pub timings: Timings,
    pub settings: Settings,
    pub limitations: Vec<&'static str>,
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

fn validate_output_dir(dir: &Path, input_files: &HashSet<PathBuf>) -> Result<()> {
    if dir.as_os_str().is_empty() {
        bail!("output directory path must not be empty");
    }
    if dir.exists() {
        if !dir.is_dir() {
            bail!(
                "output path exists and is not a directory: {}",
                dir.display()
            );
        }
        let backup_dir = dir.join(REPORT_PUBLISH_DIR);
        match fs::symlink_metadata(&backup_dir) {
            Ok(_) => bail!("{}", publish_reservation_error(&backup_dir)),
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => {
                return Err(error).with_context(|| format!("checking {}", backup_dir.display()));
            }
        }
        for file_name in ["report.json", "pairs.tsv", "report.html"] {
            let target = dir.join(file_name);
            if target.is_dir() {
                bail!(
                    "output file path is an existing directory: {}",
                    target.display()
                );
            }
            if target.exists() {
                let canonical = target.canonicalize()?;
                if input_files.contains(&canonical) {
                    bail!(
                        "output must not replace an input FASTQ: {}",
                        target.display()
                    );
                }
                for input in input_files {
                    if same_existing_file(&target, input)? {
                        bail!(
                            "output must not replace an input FASTQ: {}",
                            target.display()
                        );
                    }
                }
            }
        }
    } else {
        for ancestor in dir.ancestors() {
            if ancestor.as_os_str().is_empty() {
                break;
            }
            if ancestor.exists() {
                if !ancestor.is_dir() {
                    bail!(
                        "output ancestor exists and is not a directory: {}",
                        ancestor.display()
                    );
                }
                break;
            }
        }
    }
    Ok(())
}

fn write_opt_f64(w: &mut impl Write, v: Option<f64>, prec: usize) -> std::io::Result<()> {
    match v {
        Some(n) => write!(w, "{n:.prec$}"),
        None => w.write_all(b"NA"),
    }
}

fn publish_reservation_error(backup_dir: &Path) -> String {
    format!(
        "cannot reserve report directory {}; if it already exists, another run may be publishing or an interrupted run may need recovery",
        backup_dir.display()
    )
}

/// Serialize publishers to one directory and restore the previous reports if
/// any move fails. An interrupted publisher leaves its backups for recovery.
fn publish_reports(dir: &Path, staged: [(&str, tempfile::NamedTempFile); 3]) -> Result<()> {
    let backup_dir = dir.join(REPORT_PUBLISH_DIR);
    fs::create_dir(&backup_dir).with_context(|| publish_reservation_error(&backup_dir))?;

    let mut backed_up = Vec::new();
    let mut published = Vec::new();
    let result = (|| -> Result<()> {
        for (name, _) in &staged {
            let target = dir.join(name);
            match fs::symlink_metadata(&target) {
                Ok(metadata) if metadata.is_file() || metadata.is_symlink() => {
                    fs::rename(&target, backup_dir.join(name))
                        .with_context(|| format!("could not back up {}", target.display()))?;
                    backed_up.push(*name);
                }
                Ok(_) => bail!("report path is not a regular file: {}", target.display()),
                Err(error) if error.kind() == io::ErrorKind::NotFound => {}
                Err(error) => {
                    return Err(error).with_context(|| format!("checking {}", target.display()));
                }
            }
        }
        for (name, file) in staged {
            let target = dir.join(name);
            file.persist(&target)
                .map_err(|error| error.error)
                .with_context(|| format!("could not publish {}", target.display()))?;
            published.push(name);
        }
        Ok(())
    })();

    if let Err(error) = result {
        let mut rollback_errors = Vec::new();
        for name in published
            .iter()
            .rev()
            .filter(|name| !backed_up.contains(name))
        {
            if let Err(rollback) = fs::remove_file(dir.join(name)) {
                rollback_errors.push(format!("removing {name}: {rollback}"));
            }
        }
        for name in backed_up.into_iter().rev() {
            if let Err(rollback) = fs::rename(backup_dir.join(name), dir.join(name)) {
                rollback_errors.push(format!("restoring {name}: {rollback}"));
            }
        }
        if rollback_errors.is_empty() {
            if let Err(cleanup) = fs::remove_dir(&backup_dir) {
                return Err(error.context(format!(
                    "reports restored but could not remove {}: {cleanup}",
                    backup_dir.display()
                )));
            }
            return Err(error);
        }
        bail!(
            "{error:#}; report rollback incomplete: {}; inspect {} for remaining backups",
            rollback_errors.join(", "),
            backup_dir.display()
        );
    }

    fs::remove_dir_all(&backup_dir).with_context(|| {
        format!(
            "reports published but could not remove backups at {}",
            backup_dir.display()
        )
    })?;
    Ok(())
}

fn stage_report(parent: &Path) -> io::Result<tempfile::NamedTempFile> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        tempfile::Builder::new()
            .permissions(fs::Permissions::from_mode(0o666))
            .tempfile_in(parent)
    }
    #[cfg(not(unix))]
    {
        tempfile::NamedTempFile::new_in(parent)
    }
}

fn prepare_tsv(parent: &Path, report: &Report) -> Result<tempfile::NamedTempFile> {
    let results_by_cdna: HashMap<_, _> = report
        .results
        .iter()
        .map(|result| (result.cdna.as_str(), result))
        .collect();
    let mut writer = BufWriter::with_capacity(256 * 1024, stage_report(parent)?);
    writeln!(
        writer,
        "cDNA\toligo\texpected_pair\tshared_barcodes\tcDNA_read_coverage\tbarcode_jaccard\ttop_barcode_jaccard\tcount_cosine\tlog_count_cosine\tenough_barcodes\texpected_random_shared\tfold_enrichment\tz_score\tpreferred_pair\tpairing_status"
    )?;
    for pair in &report.pairs {
        let result = results_by_cdna
            .get(pair.cdna.as_str())
            .with_context(|| format!("missing pairing result for {}", pair.cdna))?;
        let preferred_pair = result.preferred_oligo.as_deref() == Some(pair.oligo.as_str());
        write!(
            writer,
            "{}\t{}\t{}\t{}\t",
            pair.cdna, pair.oligo, pair.expected_pair, pair.shared_barcodes
        )?;
        write_opt_f64(&mut writer, pair.cdna_read_coverage, 6)?;
        writer.write_all(b"\t")?;
        write_opt_f64(&mut writer, pair.barcode_jaccard, 6)?;
        writer.write_all(b"\t")?;
        write_opt_f64(&mut writer, pair.effective_top_jaccard(), 6)?;
        writer.write_all(b"\t")?;
        write_opt_f64(&mut writer, pair.count_cosine, 6)?;
        writer.write_all(b"\t")?;
        write_opt_f64(&mut writer, pair.log_count_cosine, 6)?;
        write!(writer, "\t{}\t", pair.sufficient_barcode_count)?;
        match &pair.random_baseline {
            Some(b) => {
                write!(writer, "{:.2}\t", b.expected_shared_barcodes)?;
                write_opt_f64(&mut writer, b.fold_enrichment, 2)?;
                writer.write_all(b"\t")?;
                write_opt_f64(&mut writer, b.z_score, 2)?;
            }
            None => writer.write_all(b"NA\tNA\tNA")?,
        }
        writeln!(writer, "\t{}\t{}", preferred_pair, result.status)?;
    }
    let output = writer
        .into_inner()
        .map_err(|error| error.into_error())
        .context("flushing buffered TSV")?;
    output.as_file().sync_all()?;
    Ok(output)
}

fn prepare_html(parent: &Path, report: &Report) -> Result<tempfile::NamedTempFile> {
    let mut output = stage_report(parent)?;
    output.write_all(html::render(report).as_bytes())?;
    output.flush()?;
    output.as_file().sync_all()?;
    Ok(output)
}

pub(crate) fn short_oligo(name: &str) -> &str {
    name.strip_suffix("/oligo").unwrap_or(name)
}

pub(crate) fn assessment_label(assessment: &str) -> &'static str {
    match assessment {
        "expected_pair_supported" => "OK",
        "suspected_cross_sample_pairing" => "SUSPECTED_MISMATCH",
        "expected_candidate_missing" => "MISSING",
        _ => "UNRESOLVED",
    }
}

fn library_qc_hint(libraries: &[Profile], cdna_name: &str, expected_oligo: &str) -> Option<String> {
    let summarize = |lib: &Profile| -> Option<String> {
        if lib.supported_barcodes >= MIN_DISTINCT_BARCODES {
            return None;
        }
        let mut scanned = 0u64;
        let mut lq = 0u64;
        let mut out = 0u64;
        let mut amb = 0u64;
        let mut short = 0u64;
        for f in &lib.files {
            scanned += f.scanned_records;
            lq += f.low_quality_barcode;
            out += f.outside_whitelist;
            amb += f.ambiguous_barcode;
            short += f.too_short;
        }
        let reason = if scanned == 0 {
            "0 reads".to_owned()
        } else {
            let top = [
                (lq, "low_quality"),
                (out, "outside_whitelist"),
                (amb, "ambiguous"),
                (short, "too_short"),
            ]
            .into_iter()
            .max_by_key(|x| x.0)
            .unwrap();
            let pct = (top.0 as f64 / scanned as f64) * 100.0;
            if pct >= 10.0 {
                format!("{pct:.0}% {}", top.1)
            } else {
                format!("{scanned} reads")
            }
        };
        Some(format!(
            "{}: {} supported, {reason}",
            lib.role, lib.supported_barcodes
        ))
    };

    let mut hints = Vec::new();
    for target in [cdna_name, expected_oligo] {
        if let Some(lib) = libraries.iter().find(|l| l.name == target) {
            if let Some(h) = summarize(lib) {
                hints.push(h);
            }
        }
    }
    (!hints.is_empty()).then(|| hints.join("; "))
}

pub(crate) fn format_warnings(result: &SampleResult, libraries: &[Profile]) -> String {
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
        } else if matches!(
            result.status,
            "insufficient_data" | "no_shared_barcodes" | "insufficient_shared_barcodes"
        ) {
            if let Some(hint) = library_qc_hint(libraries, &result.cdna, &result.expected_oligo) {
                parts.push(format!("{} ({hint})", result.status));
            } else {
                parts.push(result.status.to_owned());
            }
        } else {
            parts.push(result.status.to_owned());
        }
    }
    if let Some(other) = &result.mutual_swap_with {
        parts.push(format!("mutual_swap_with={other}"));
    }
    if !result.shared_preferred_oligo_with.is_empty() {
        parts.push(format!(
            "shared_target_with={}",
            result.shared_preferred_oligo_with.join(",")
        ));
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

fn colorize_assessment(label: &str) -> String {
    let code = match label {
        "OK" => "\x1b[32m",
        "SUSPECTED_MISMATCH" => "\x1b[31m",
        _ => "\x1b[33m",
    };
    format!("{code}{label}\x1b[0m")
}

fn format_summary_row(cells: [&str; 8], widths: &[usize; 8], use_color: bool) -> String {
    let mut line = String::new();
    for (i, cell) in cells[..7].iter().enumerate() {
        let padding = std::iter::repeat_n(' ', widths[i] - cell.width());
        if (4..=6).contains(&i) {
            line.extend(padding);
            line.push_str(cell);
        } else {
            if i == 1 && use_color {
                line.push_str(&colorize_assessment(cell));
            } else {
                line.push_str(cell);
            }
            line.extend(padding);
        }
        line.push_str("  ");
    }
    line.push_str(cells[7]);
    line
}

fn print_progress(message: std::fmt::Arguments<'_>) -> std::io::Result<()> {
    let mut stdout = std::io::stdout().lock();
    writeln!(stdout, "[Progress] {message}")?;
    stdout.flush()
}

fn print_summary_table(report: &Report, output_dir: &Path, unit: &str) {
    let limited_files = report
        .libraries
        .iter()
        .flat_map(|library| &library.files)
        .filter(|file| file.record_limit_reached)
        .count();
    if limited_files > 0 {
        println!(
            "Note: --reads {} left EOF unverified for {limited_files} FASTQ file(s); prefix results are order-sensitive and unread tails are not validated.",
            report.settings.reads_per_file
        );
    }
    let headers = [
        if report.chemistry.is_some() {
            "Pool"
        } else {
            "Sample"
        },
        "Assessment",
        "Expected",
        "Preferred",
        "ExpCos",
        "PrefCos",
        "Ratio",
        "Warnings",
    ];
    let rows: Vec<[String; 8]> = report
        .results
        .iter()
        .map(|r| {
            let preferred = r.preferred_oligo.as_deref().map(short_oligo).unwrap_or("-");
            let exp_cos = r
                .expected_pair_count_cosine
                .map(|v| format!("{v:.3}"))
                .unwrap_or_else(|| "-".into());
            let pref_cos = r
                .preferred_pair_count_cosine
                .map(|v| format!("{v:.3}"))
                .unwrap_or_else(|| "-".into());
            let ratio = match r.count_cosine_ratio {
                Some(v) => format!("{v:.1}x"),
                None if r.preferred_pair_count_cosine.is_some_and(|v| v > 0.0)
                    && r.eligible_candidates.len() >= 2 =>
                {
                    "only".into()
                }
                None => "-".into(),
            };
            [
                r.sample.clone(),
                assessment_label(r.assessment).to_owned(),
                short_oligo(&r.expected_oligo).to_owned(),
                preferred.to_owned(),
                exp_cos,
                pref_cos,
                ratio,
                format_warnings(r, &report.libraries),
            ]
        })
        .collect();

    let mut widths = headers.map(UnicodeWidthStr::width);
    for row in &rows {
        for (i, cell) in row.iter().enumerate() {
            widths[i] = widths[i].max(cell.width());
        }
    }

    let use_color = std::io::stdout().is_terminal() && std::env::var_os("NO_COLOR").is_none();

    println!("{}", format_summary_row(headers, &widths, false));
    for row in &rows {
        println!(
            "{}",
            format_summary_row(row.each_ref().map(String::as_str), &widths, use_color)
        );
    }

    if report.results.len() > 10 {
        let mut attention: Vec<&[String; 8]> = rows.iter().filter(|row| row[1] != "OK").collect();
        attention.sort_by(|a, b| {
            let sev = |s: &str| match s {
                "SUSPECTED_MISMATCH" => 0u8,
                "MISSING" => 1,
                _ => 2,
            };
            sev(&a[1]).cmp(&sev(&b[1])).then_with(|| a[0].cmp(&b[0]))
        });
        if !attention.is_empty() {
            println!();
            println!("Attention ({} non-OK {unit}):", attention.len());
            for row in attention.iter().take(20) {
                println!(
                    "  {} [{}] expected={} preferred={} ({})",
                    row[0], row[1], row[2], row[3], row[7]
                );
            }
            if attention.len() > 20 {
                println!(
                    "  ... and {} more non-OK {unit} (see report.html or report.json)",
                    attention.len() - 20
                );
            }
        }
    }

    let mode_tag = match (report.chemistry, report.read_order) {
        (Some(_), Some(ReadOrder::R1R2)) => "C6 R1->R2",
        (Some(_), _) => "C6 R2->R1",
        (None, _) => "C4 R1",
    };

    println!();
    println!(
        "Summary: {} {unit} ({} ok, {} suspected mismatch, {} unresolved, {} expected candidate missing) [{}] | {:.2}M reads in {:.2}s ({} threads)",
        report.summary.total_samples,
        report.summary.expected_pair_supported,
        report.summary.suspected_cross_sample_pairing,
        report.summary.unresolved,
        report.summary.expected_candidate_missing,
        mode_tag,
        report.timings.scanned_records as f64 / 1e6,
        report.timings.total_seconds,
        report.timings.threads,
    );
    println!(
        "Output:  {} (report.json, pairs.tsv, report.html)",
        output_dir.display()
    );
}

fn run(args: Args) -> Result<()> {
    let run_started = Instant::now();
    let discover_started = Instant::now();
    let c6 = args.chemistry == Chemistry::C6;
    if !c6 && args.read_order.is_some() {
        bail!("--read-order requires --chemistry c6");
    }
    let read_order = c6.then(|| args.read_order.unwrap_or(ReadOrder::R2R1));
    let selected = match read_order {
        Some(ReadOrder::R2R1) => ReadType::R2,
        _ => ReadType::R1,
    };
    print_progress(format_args!("Discovering input FASTQ files..."))?;
    let samples = discover(&args.inputs, selected)?;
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
    validate_output_dir(&args.output, &input_files)?;
    let settings = Settings {
        reads_per_file: args.reads,
        min_support: args.min_support,
    };
    let rules = BarcodeRules::load(args.chemistry)?;
    let mut libraries = Vec::with_capacity(samples.len() * 2);
    for sample in &samples {
        for (role, library, layout) in [
            (CDNA_ROLE, &sample.cdna, args.cdna_layout),
            (OLIGO_ROLE, &sample.oligo, args.oligo_layout),
        ] {
            let paths = match selected {
                ReadType::R1 => &library.r1,
                ReadType::R2 => &library.r2,
            };
            libraries.push(LibrarySpec {
                name: library_name(&sample.name, role),
                sample: sample.name.clone(),
                role,
                directory: library.directory.clone(),
                paths: paths.clone(),
                r1_files: c6.then(|| library.r1.clone()),
                r2_files: library.r2.clone(),
                layout,
            });
        }
    }
    let file_count: usize = libraries.iter().map(|library| library.paths.len()).sum();
    let requested = args.threads.unwrap_or_else(|| auto_threads(file_count));
    if requested == 0 {
        bail!("--threads must be at least 1");
    }
    let threads = requested.min(file_count.max(1));
    let chemistry = if c6 { "C6" } else { "C4" };
    let unit = if c6 { "pool(s)" } else { "sample(s)" };
    print_progress(format_args!(
        "Scanning {file_count} FASTQ file(s) from {} {unit} with {threads} thread(s) ({chemistry}, physical {selected:?})...",
        samples.len()
    ))?;
    let progress = ScanProgress::default();
    let scan_started = Instant::now();
    let (mut profiles, build) = std::thread::scope(|scope| {
        let (stop, updates) = mpsc::channel::<()>();
        let progress = &progress;
        let reporter = scope.spawn(move || -> std::io::Result<()> {
            while let Err(RecvTimeoutError::Timeout) = updates.recv_timeout(Duration::from_secs(30))
            {
                let (completed, reads) = progress.snapshot();
                print_progress(format_args!(
                    "Scanning: {completed}/{file_count} files complete, {reads} reads scanned, {:.0}s elapsed.",
                    scan_started.elapsed().as_secs_f64()
                ))?;
            }
            Ok(())
        });
        let result = build_all(libraries, settings, &rules, threads, progress);
        drop(stop);
        let progress_result = reporter.join().expect("scan progress reporter panicked");
        let scanned = result?;
        progress_result?;
        Ok::<_, anyhow::Error>(scanned)
    })?;
    let (completed, reads) = progress.snapshot();
    print_progress(format_args!(
        "Scan complete: {completed}/{file_count} files, {reads} reads. Comparing libraries..."
    ))?;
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
    let num_oligos = oligo_indices.len();
    let pairs: Vec<Pair> = if threads <= 1 || cdna_indices.len() <= 1 {
        let mut out = Vec::with_capacity(cdna_indices.len() * num_oligos);
        for &ci in &cdna_indices {
            let c = &profiles[ci];
            for &oi in &oligo_indices {
                out.push(compare::compare(
                    c,
                    &profiles[oi],
                    MIN_DISTINCT_BARCODES,
                    !c6,
                ));
            }
        }
        out
    } else {
        let next_row = AtomicUsize::new(0);
        let mut row_slots: Vec<Vec<Pair>> = (0..cdna_indices.len()).map(|_| Vec::new()).collect();
        let worker_count = threads.min(cdna_indices.len());
        let profiles_ref = &profiles;
        let cdna_ref = &cdna_indices;
        let oligo_ref = &oligo_indices;
        std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(worker_count);
            for _ in 0..worker_count {
                let next_row = &next_row;
                handles.push(scope.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let idx = next_row.fetch_add(1, Ordering::Relaxed);
                        if idx >= cdna_ref.len() {
                            break;
                        }
                        let c = &profiles_ref[cdna_ref[idx]];
                        let mut row = Vec::with_capacity(num_oligos);
                        for &oi in oligo_ref {
                            row.push(compare::compare(
                                c,
                                &profiles_ref[oi],
                                MIN_DISTINCT_BARCODES,
                                !c6,
                            ));
                        }
                        local.push((idx, row));
                    }
                    local
                }));
            }
            for handle in handles {
                for (idx, row) in handle.join().expect("compare worker panicked") {
                    row_slots[idx] = row;
                }
            }
        });
        row_slots.into_iter().flatten().collect()
    };
    let compare_seconds = compare_started.elapsed().as_secs_f64();

    // Release count tables now that all pairwise comparisons are complete.
    for profile in &mut profiles {
        profile.clear_counts();
    }

    let rank_started = Instant::now();
    // Pairs are row-major: rank only the current cDNA row, not the full matrix.
    let row = |index: usize| &pairs[index * num_oligos..(index + 1) * num_oligos];
    let mut results: Vec<SampleResult> = cdna_indices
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
                mutual_swap_with: None,
                shared_preferred_oligo_with: Vec::new(),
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

    // Detect mutual swaps and shared preferred oligo targets across samples.
    let mut preferred_by_sample: HashMap<String, String> = HashMap::new();
    let mut claimants_by_oligo: HashMap<String, Vec<String>> = HashMap::new();
    for r in &results {
        if let Some(pref) = &r.preferred_oligo {
            preferred_by_sample.insert(r.sample.clone(), pref.clone());
            claimants_by_oligo
                .entry(pref.clone())
                .or_default()
                .push(r.sample.clone());
        }
    }
    for r in &mut results {
        if r.assessment == "suspected_cross_sample_pairing" {
            if let Some(pref) = &r.preferred_oligo {
                let target_sample = short_oligo(pref);
                if preferred_by_sample
                    .get(target_sample)
                    .is_some_and(|their_pref| their_pref == &r.expected_oligo)
                {
                    r.mutual_swap_with = Some(target_sample.to_owned());
                }
            }
        }
        if let Some(pref) = &r.preferred_oligo {
            if let Some(claimants) = claimants_by_oligo.get(pref) {
                if claimants.len() > 1 {
                    let mut others: Vec<String> = claimants
                        .iter()
                        .filter(|s| *s != &r.sample)
                        .cloned()
                        .collect();
                    others.sort();
                    r.shared_preferred_oligo_with = others;
                }
            }
        }
    }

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
        schema_version: REPORT_SCHEMA_VERSION,
        tool_version: env!("CARGO_PKG_VERSION"),
        method: if c6 {
            "exact_whitelisted_C6_CB1_CB2_CB3_v11_raw_cosine_decision"
        } else {
            "exact_whitelisted_CB1_CB2_v11_raw_cosine_decision"
        },
        whitelist_segments: rules.whitelist_size_per_segment(),
        chemistry: c6.then_some(args.chemistry),
        read_order,
        summary,
        results,
        libraries: profiles,
        pairs,
        timings,
        settings,
        limitations: vec![
            "Raw count cosine selects the relative candidate; log1p-count cosine, top-10k barcode Jaccard, and read coverage are diagnostics. Full-set barcode Jaccard is descriptive only. No calibrated same-sample decision or p-value.",
            if c6 {
                "C6 random overlap baseline is unavailable. Each result represents a pooled library batch; within-pool sample assignment was not analysed."
            } else {
                "Random uniform baseline assumes independent, uniform barcode selection from the 1536^2 combinations. It provides an explanatory null model for single-pair or technical evaluation, not a calibrated biological match probability."
            },
            "At least 100 shared supported barcodes are required before selecting a candidate; this quantity safeguard is not a calibrated match threshold.",
            "scan_wall_seconds includes merging and profile assembly; merge_seconds is an overlapping subset, not an additional stage.",
            "Raw and log1p-count cosine are correlated evidence, not independent validation; log cosine is not invariant to sequencing depth.",
            "Abundance tiers include all boundary ties; a flat count distribution has no high-abundance discrimination.",
            "Fully tied metrics do not distinguish candidates; ranking_basis and informative_metrics describe which metrics contribute.",
            "Only technical library compatibility can be assessed; donor identity is not established.",
            "Sample directory names only label the expected cDNA/oligo pair; they are not biological evidence.",
            "Whitelist barcodes are reused across experiments; high overlap alone is not proof.",
            "Coverage uses supported reads, not deduplicated molecules; PCR and depth can bias it.",
            "By default every read in the selected FASTQ mate is counted. --reads N counts up to N reads per file; incomplete scans are order-sensitive and leave unread tails unvalidated.",
            "Only the built-in C4 and C6 barcode layouts are supported; custom structures and C4 v1HT non-dark are unsupported.",
            "Fixed Q20 minimum at each barcode base, exact whitelist matching, fixed abundance tier cutoffs and a 100-barcode ranking floor are built in, not configurable.",
            "Exact whitelist matches only; no mismatch correction and no oligo-derived correction of cDNA.",
            "Only the selected FASTQ mate is analysed; the opposite mate is listed for review when present and not validated as a pair.",
        ],
    };
    print_progress(format_args!("Comparison complete. Writing reports..."))?;
    std::fs::create_dir_all(&args.output)
        .with_context(|| format!("creating output directory {}", args.output.display()))?;
    let mut json_writer = BufWriter::with_capacity(256 * 1024, stage_report(&args.output)?);
    if report.pairs.len() > 10_000 {
        serde_json::to_writer(&mut json_writer, &report)?;
    } else {
        serde_json::to_writer_pretty(&mut json_writer, &report)?;
    }
    writeln!(json_writer)?;
    let json_tmp = json_writer
        .into_inner()
        .map_err(|error| error.into_error())
        .context("flushing buffered JSON")?;
    json_tmp.as_file().sync_all()?;
    let tsv_tmp = prepare_tsv(&args.output, &report)?;
    let html_tmp = prepare_html(&args.output, &report)?;

    publish_reports(
        &args.output,
        [
            ("pairs.tsv", tsv_tmp),
            ("report.html", html_tmp),
            ("report.json", json_tmp),
        ],
    )?;
    print_summary_table(&report, &args.output, unit);
    Ok(())
}

fn main() {
    if let Err(error) = run(Args::parse()) {
        eprintln!("Error: {error:#}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod output_tests {
    use super::*;

    #[cfg(unix)]
    #[test]
    fn failed_report_publish_restores_previous_set() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let dir = dir.path();
        for previous_tsv in [Some("old TSV"), None] {
            fs::write(dir.join("report.json"), "old JSON")?;
            fs::write(dir.join("report.html"), "old HTML")?;
            if let Some(tsv) = previous_tsv {
                fs::write(dir.join("pairs.tsv"), tsv)?;
            }
            let report_file = |contents: &str| -> Result<tempfile::NamedTempFile> {
                let mut file = tempfile::NamedTempFile::new_in(dir)?;
                file.write_all(contents.as_bytes())?;
                Ok(file)
            };
            let tsv = report_file("new TSV")?;
            let html = report_file("new HTML")?;
            let json = report_file("new JSON")?;
            // Force the second publish to fail after the TSV has been installed.
            fs::remove_file(html.path())?;
            let error = publish_reports(
                dir,
                [
                    ("pairs.tsv", tsv),
                    ("report.html", html),
                    ("report.json", json),
                ],
            )
            .unwrap_err();
            assert!(error.to_string().contains("could not publish"));
            assert!(error.to_string().contains("report.html"));
            assert_eq!(fs::read_to_string(dir.join("report.json"))?, "old JSON");
            assert_eq!(fs::read_to_string(dir.join("report.html"))?, "old HTML");
            assert_eq!(
                fs::read_to_string(dir.join("pairs.tsv")).ok().as_deref(),
                previous_tsv
            );
            assert!(!dir.join(".library-pair-check-publish").exists());
            if previous_tsv.is_some() {
                fs::remove_file(dir.join("pairs.tsv"))?;
            }
        }
        Ok(())
    }

    #[test]
    fn format_warnings_preserves_undefined_baseline_values() {
        let full = compare::compute_random_baseline(compare::TOTAL_BARCODE_COMBINATIONS, 100, 100)
            .unwrap();
        let res = SampleResult {
            sample: "S1".into(),
            cdna: "S1/cDNA".into(),
            expected_oligo: "S1/oligo".into(),
            preferred_oligo: None,
            status: "single_candidate_unresolved",
            assessment: "unresolved",
            count_cosine_margin: None,
            count_cosine_ratio: None,
            expected_pair_shared_barcodes: Some(100),
            expected_pair_count_cosine: Some(0.5),
            preferred_pair_shared_barcodes: None,
            preferred_pair_count_cosine: None,
            best_cross_sample_oligo: None,
            best_cross_sample_shared_barcodes: None,
            mutual_swap_with: None,
            shared_preferred_oligo_with: vec![],
            diagnostics: Diagnostics {
                log_cosine_agrees: None,
                overlap_agrees: None,
                coverage_agrees: None,
                log_count_cosine_margin: None,
                coverage_margin: None,
                warnings: vec![],
            },
            expected_pair_baseline: Some(full),
            preferred_pair_baseline: None,
            count_cosine_leader: None,
            count_cosine_leader_baseline: None,
            eligible_candidates: vec!["S1/oligo".into()],
            metric_leaders: BTreeMap::new(),
            informative_metrics: vec![],
            ranking_basis: "descriptive_only",
        };
        let warnings = format_warnings(&res, &[]);
        assert!(warnings.contains("z=NA"));
        assert!(warnings.contains("fold=1.0x"));
    }
}
