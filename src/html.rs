use crate::{assessment_label, format_warnings, short_oligo, Report};
use serde::Serialize;
use std::collections::HashMap;
use std::fmt::Write as _;

fn escape_html(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for ch in text.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            _ => out.push(ch),
        }
    }
    out
}

fn escape_script_json(json: &str) -> String {
    let mut out = String::with_capacity(json.len());
    for ch in json.chars() {
        match ch {
            '<' => out.push_str("\\u003c"),
            '>' => out.push_str("\\u003e"),
            '&' => out.push_str("\\u0026"),
            _ => out.push(ch),
        }
    }
    out
}

fn base64_encode(bytes: &[u8]) -> String {
    const TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let b0 = chunk[0] as usize;
        let b1 = chunk.get(1).copied().unwrap_or(0) as usize;
        let b2 = chunk.get(2).copied().unwrap_or(0) as usize;
        let n = (b0 << 16) | (b1 << 8) | b2;
        out.push(TABLE[(n >> 18) & 0x3F] as char);
        out.push(TABLE[(n >> 12) & 0x3F] as char);
        out.push(if chunk.len() > 1 {
            TABLE[(n >> 6) & 0x3F] as char
        } else {
            '='
        });
        out.push(if chunk.len() > 2 {
            TABLE[n & 0x3F] as char
        } else {
            '='
        });
    }
    out
}

fn format_reads(n: u64) -> String {
    let f = n as f64;
    if n >= 1_000_000_000 {
        format!("{:.2}B", f / 1e9)
    } else if n >= 1_000_000 {
        format!("{:.2}M", f / 1e6)
    } else if n >= 1_000 {
        format!("{:.1}K", f / 1e3)
    } else {
        n.to_string()
    }
}

fn format_duration(secs: f64) -> String {
    if secs >= 3600.0 {
        let total = secs.round() as u64;
        let h = total / 3600;
        let m = (total % 3600) / 60;
        let s = total % 60;
        format!("{h}h {m}m {s}s")
    } else if secs >= 60.0 {
        let m = (secs / 60.0).floor() as u64;
        let s = secs - (m as f64) * 60.0;
        format!("{m}m {s:.1}s")
    } else {
        format!("{secs:.2}s")
    }
}

fn format_commas(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

fn quantize_metric(val: Option<f64>) -> u16 {
    match val {
        Some(v) if v.is_finite() => (v.clamp(0.0, 1.0) * 10_000.0).round() as u16,
        _ => u16::MAX,
    }
}

fn render_svg_histogram(title: &str, labels: &[String], counts: &[usize], color: &str) -> String {
    let max_c = counts.iter().copied().max().unwrap_or(1).max(1);
    let w = 340.0f64;
    let h = 110.0f64;
    let pad_l = 8.0f64;
    let pad_r = 8.0f64;
    let pad_t = 18.0f64;
    let pad_b = 22.0f64;
    let plot_w = w - pad_l - pad_r;
    let plot_h = h - pad_t - pad_b;
    let n = counts.len().max(1);
    let step = plot_w / n as f64;
    let bar_w = (step - 4.0).max(4.0);
    let base_y = pad_t + plot_h;

    let mut svg = String::with_capacity(1024);
    let _ = write!(
        svg,
        "<div class=\"hist-card\"><div class=\"hist-title\">{}</div><svg viewBox=\"0 0 {} {}\" class=\"hist-svg\"><line x1=\"{pad_l:.1}\" y1=\"{base_y:.1}\" x2=\"{:.1}\" y2=\"{base_y:.1}\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>",
        escape_html(title),
        w,
        h,
        w - pad_r,
    );
    for (i, &c) in counts.iter().enumerate() {
        let bar_h = if c == 0 {
            0.0
        } else {
            ((c as f64 / max_c as f64) * plot_h).max(2.0)
        };
        let x = pad_l + i as f64 * step + (step - bar_w) * 0.5;
        let y = base_y - bar_h;
        let _ = write!(
            svg,
            "<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{bar_w:.1}\" height=\"{bar_h:.1}\" rx=\"1.5\" fill=\"{color}\"><title>{}: {c}</title></rect>",
            escape_html(&labels[i]),
        );
        if c > 0 {
            let _ = write!(
                svg,
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" class=\"hist-val\">{c}</text>",
                x + bar_w * 0.5,
                (y - 3.0).max(9.0),
            );
        }
        let _ = write!(
            svg,
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" class=\"hist-lbl\">{}</text>",
            x + bar_w * 0.5,
            h - 6.0,
            escape_html(&labels[i]),
        );
    }
    svg.push_str("</svg></div>");
    svg
}

#[derive(Serialize)]
struct HeatmapPayload<'a> {
    cdnas: Vec<&'a str>,
    oligos: Vec<&'a str>,
    cc: String,
    lc: String,
    rc: String,
    jc: String,
    sb: String,
}

#[derive(Serialize)]
struct ResultRow<'a> {
    sample: &'a str,
    assessment: &'static str,
    expected: &'a str,
    preferred: &'a str,
    exp_cos: Option<f64>,
    pref_cos: Option<f64>,
    ratio: Option<f64>,
    ratio_only: bool,
    topology: String,
    warnings: String,
    log_disagrees: bool,
    has_warning: bool,
    is_non_ok: bool,
    is_mismatch: bool,
    is_unresolved: bool,
}

#[derive(Serialize)]
struct LibraryRow<'a> {
    name: &'a str,
    role: &'a str,
    scanned: u64,
    valid_pct: f64,
    outside_pct: f64,
    lowq_pct: f64,
    ambig_pct: f64,
    short_pct: f64,
    observed: usize,
    supported: usize,
    effective: Option<f64>,
}

pub fn render(report: &Report) -> String {
    let mut html = String::with_capacity(48 * 1024);
    let mode_label = match (report.chemistry, report.read_order) {
        (Some(_), Some(crate::ReadOrder::R1R2)) => "C6 (R1->R2)",
        (Some(_), _) => "C6 (R2->R1)",
        (None, _) => "C4 (R1)",
    };
    let unresolved = report.summary.unresolved + report.summary.expected_candidate_missing;
    let log_disagree_count = report
        .results
        .iter()
        .filter(|r| r.diagnostics.log_cosine_agrees == Some(false))
        .count();

    let cdnas: Vec<&str> = report
        .libraries
        .iter()
        .filter(|l| l.role == "cDNA")
        .map(|l| l.name.strip_suffix("/cDNA").unwrap_or(l.name.as_str()))
        .collect();
    let oligos: Vec<&str> = report
        .libraries
        .iter()
        .filter(|l| l.role == "oligo")
        .map(|l| short_oligo(&l.name))
        .collect();

    let cdna_names: Vec<&str> = report
        .libraries
        .iter()
        .filter(|l| l.role == "cDNA")
        .map(|l| l.name.as_str())
        .collect();
    let oligo_names: Vec<&str> = report
        .libraries
        .iter()
        .filter(|l| l.role == "oligo")
        .map(|l| l.name.as_str())
        .collect();

    let pair_map: HashMap<(&str, &str), &crate::Pair> = report
        .pairs
        .iter()
        .map(|p| ((p.cdna.as_str(), p.oligo.as_str()), p))
        .collect();
    let total_cells = cdna_names.len() * oligo_names.len();
    let mut cc_bytes = Vec::with_capacity(total_cells * 2);
    let mut lc_bytes = Vec::with_capacity(total_cells * 2);
    let mut rc_bytes = Vec::with_capacity(total_cells * 2);
    let mut jc_bytes = Vec::with_capacity(total_cells * 2);
    let mut sb_bytes = Vec::with_capacity(total_cells * 4);
    for &c in &cdna_names {
        for &o in &oligo_names {
            if let Some(p) = pair_map.get(&(c, o)) {
                cc_bytes.extend_from_slice(&quantize_metric(p.count_cosine).to_le_bytes());
                lc_bytes.extend_from_slice(&quantize_metric(p.log_count_cosine).to_le_bytes());
                rc_bytes.extend_from_slice(&quantize_metric(p.cdna_read_coverage).to_le_bytes());
                jc_bytes
                    .extend_from_slice(&quantize_metric(p.effective_top_jaccard()).to_le_bytes());
                sb_bytes.extend_from_slice(
                    &(p.shared_barcodes.min(u32::MAX as usize) as u32).to_le_bytes(),
                );
            } else {
                cc_bytes.extend_from_slice(&u16::MAX.to_le_bytes());
                lc_bytes.extend_from_slice(&u16::MAX.to_le_bytes());
                rc_bytes.extend_from_slice(&u16::MAX.to_le_bytes());
                jc_bytes.extend_from_slice(&u16::MAX.to_le_bytes());
                sb_bytes.extend_from_slice(&0u32.to_le_bytes());
            }
        }
    }

    let payload_json = escape_script_json(
        &serde_json::to_string(&HeatmapPayload {
            cdnas,
            oligos,
            cc: base64_encode(&cc_bytes),
            lc: base64_encode(&lc_bytes),
            rc: base64_encode(&rc_bytes),
            jc: base64_encode(&jc_bytes),
            sb: base64_encode(&sb_bytes),
        })
        .unwrap_or_else(|_| "{}".to_owned()),
    );

    let result_rows: Vec<ResultRow<'_>> = report
        .results
        .iter()
        .map(|r| {
            let label = assessment_label(r.assessment);
            let preferred = r.preferred_oligo.as_deref().map(short_oligo).unwrap_or("-");
            let ratio_only = r.count_cosine_ratio.is_none()
                && r.preferred_pair_count_cosine.is_some_and(|v| v > 0.0)
                && r.eligible_candidates.len() >= 2;
            let mut topo = Vec::new();
            if let Some(other) = &r.mutual_swap_with {
                topo.push(format!("mutual_swap:{other}"));
            }
            if !r.shared_preferred_oligo_with.is_empty() {
                topo.push(format!(
                    "shared_target:{}",
                    r.shared_preferred_oligo_with.join(",")
                ));
            }
            let topology = if topo.is_empty() {
                "-".to_owned()
            } else {
                topo.join("; ")
            };
            let warnings = format_warnings(r, &report.libraries);
            let log_disagrees = r.diagnostics.log_cosine_agrees == Some(false);
            let has_warning = label != "OK" || !r.diagnostics.warnings.is_empty();
            ResultRow {
                sample: &r.sample,
                assessment: label,
                expected: short_oligo(&r.expected_oligo),
                preferred,
                exp_cos: r.expected_pair_count_cosine,
                pref_cos: r.preferred_pair_count_cosine,
                ratio: r.count_cosine_ratio,
                ratio_only,
                topology,
                warnings,
                log_disagrees,
                has_warning,
                is_non_ok: label != "OK",
                is_mismatch: label == "SUSPECTED_MISMATCH",
                is_unresolved: label == "UNRESOLVED" || label == "MISSING",
            }
        })
        .collect();
    let results_json = escape_script_json(
        &serde_json::to_string(&result_rows).unwrap_or_else(|_| "[]".to_owned()),
    );

    let lib_rows: Vec<LibraryRow<'_>> = report
        .libraries
        .iter()
        .map(|lib| {
            let mut scanned = 0u64;
            let mut valid = 0u64;
            let mut out = 0u64;
            let mut lq = 0u64;
            let mut amb = 0u64;
            let mut short = 0u64;
            for f in &lib.files {
                scanned += f.scanned_records;
                valid += f.valid_records;
                out += f.outside_whitelist;
                lq += f.low_quality_barcode;
                amb += f.ambiguous_barcode;
                short += f.too_short;
            }
            let pct = |n: u64| -> f64 {
                if scanned == 0 {
                    0.0
                } else {
                    (n as f64 / scanned as f64) * 100.0
                }
            };
            LibraryRow {
                name: &lib.name,
                role: lib.role,
                scanned,
                valid_pct: pct(valid),
                outside_pct: pct(out),
                lowq_pct: pct(lq),
                ambig_pct: pct(amb),
                short_pct: pct(short),
                observed: lib.observed_barcodes,
                supported: lib.supported_barcodes,
                effective: lib.count_effective_barcodes,
            }
        })
        .collect();
    let libs_json =
        escape_script_json(&serde_json::to_string(&lib_rows).unwrap_or_else(|_| "[]".to_owned()));

    let max_exp_cos = report
        .results
        .iter()
        .filter_map(|r| r.expected_pair_count_cosine)
        .fold(0.0f64, f64::max);
    let cos_upper = if max_exp_cos > 0.25 { 1.0 } else { 0.25 };
    let cos_bins = 5usize;
    let mut cos_counts = vec![0usize; cos_bins];
    let mut cos_labels = Vec::with_capacity(cos_bins);
    for i in 0..cos_bins {
        let lo = (i as f64 / cos_bins as f64) * cos_upper;
        let hi = ((i + 1) as f64 / cos_bins as f64) * cos_upper;
        cos_labels.push(format!("{lo:.2}-{hi:.2}"));
    }
    for r in &report.results {
        if let Some(v) = r.expected_pair_count_cosine {
            let idx = ((v / cos_upper) * cos_bins as f64).floor() as usize;
            cos_counts[idx.min(cos_bins - 1)] += 1;
        }
    }

    let ratio_labels: Vec<String> = ["<1.5x", "1.5-2x", "2-3x", "3-5x", "5-10x", "10x+/only"]
        .into_iter()
        .map(String::from)
        .collect();
    let mut ratio_counts = vec![0usize; 6];
    for row in &result_rows {
        if let Some(v) = row.ratio {
            let idx = if v < 1.5 {
                0
            } else if v < 2.0 {
                1
            } else if v < 3.0 {
                2
            } else if v < 5.0 {
                3
            } else if v < 10.0 {
                4
            } else {
                5
            };
            ratio_counts[idx] += 1;
        } else if row.ratio_only {
            ratio_counts[5] += 1;
        }
    }

    let valid_labels: Vec<String> = ["<50%", "50-70%", "70-80%", "80-90%", "90%+"]
        .into_iter()
        .map(String::from)
        .collect();
    let mut valid_counts = vec![0usize; 5];
    for lib in &lib_rows {
        let idx = if lib.valid_pct < 50.0 {
            0
        } else if lib.valid_pct < 70.0 {
            1
        } else if lib.valid_pct < 80.0 {
            2
        } else if lib.valid_pct < 90.0 {
            3
        } else {
            4
        };
        valid_counts[idx] += 1;
    }

    let mut attention_rows: Vec<&ResultRow<'_>> =
        result_rows.iter().filter(|r| r.is_non_ok).collect();
    attention_rows.sort_by(|a, b| {
        let rank = |r: &ResultRow<'_>| -> u8 {
            if r.is_mismatch {
                0
            } else if r.assessment == "MISSING" {
                1
            } else {
                2
            }
        };
        rank(a).cmp(&rank(b)).then_with(|| a.sample.cmp(b.sample))
    });

    let _ = writeln!(
        html,
        r#"<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>library-pair-check Report</title>
<style>
  :root {{
    --bg: #ffffff;
    --surface: #f8f9fa;
    --border: #e5e7eb;
    --text: #111827;
    --text-2: #374151;
    --muted: #6b7280;
    --ink: #1f2937;
    --ok-bg: #f0fdf4; --ok-fg: #166534; --ok-bd: #bbf7d0;
    --bad-bg: #fef2f2; --bad-fg: #991b1b; --bad-bd: #fecaca;
    --warn-bg: #fffbeb; --warn-fg: #92400e; --warn-bd: #fde68a;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    padding: 28px 20px 44px;
    font-family: "Helvetica Neue", -apple-system, BlinkMacSystemFont, "Segoe UI", "PingFang SC", "Hiragino Sans GB", Arial, sans-serif;
    -webkit-font-smoothing: antialiased;
    -moz-osx-font-smoothing: grayscale;
    text-rendering: optimizeLegibility;
    background: var(--bg);
    color: var(--ink);
    font-size: 14px;
    line-height: 1.55;
  }}
  .wrap {{ max-width: 1100px; margin: 0 auto; }}
  header {{
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: baseline;
    gap: 8px 16px;
    padding-bottom: 12px;
    margin-bottom: 16px;
    border-bottom: 1px solid var(--border);
  }}
  h1 {{ margin: 0; font-size: 20px; font-weight: 600; letter-spacing: -0.015em; }}
  .meta {{ color: var(--muted); font-size: 12.5px; }}

  .kpis {{
    display: grid;
    grid-template-columns: repeat(5, 1fr);
    border: 1px solid var(--border);
    border-radius: 6px;
    margin-bottom: 16px;
    overflow: hidden;
    background: var(--bg);
  }}
  @media (max-width: 720px) {{ .kpis {{ grid-template-columns: repeat(2, 1fr); }} }}
  .kpi {{
    padding: 10px 14px;
    cursor: pointer;
    border-right: 1px solid var(--border);
    transition: background .12s;
  }}
  .kpi:last-child {{ border-right: none; }}
  .kpi:hover {{ background: var(--surface); }}
  .kpi .label {{ font-size: 12px; color: var(--muted); letter-spacing: 0.01em; }}
  .kpi .val {{ font-size: 22px; font-weight: 600; margin-top: 2px; font-variant-numeric: tabular-nums; color: var(--text); }}
  .kpi.ok .val {{ color: var(--ok-fg); }}
  .kpi.bad .val {{ color: var(--bad-fg); }}
  .kpi.warn .val {{ color: var(--warn-fg); }}

  .attn {{
    background: #fafafa;
    border: 1px solid var(--border);
    border-left: 3px solid #b45309;
    border-radius: 4px;
    padding: 10px 14px;
    margin-bottom: 16px;
  }}
  .attn h2 {{ margin: 0; font-size: 14px; font-weight: 600; color: var(--text); }}
  .attn-head {{ display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 8px; margin-bottom: 6px; }}
  .attn-more {{ margin-top: 6px; font-size: 12.5px; color: var(--muted); }}
  .attn-more summary {{ cursor: pointer; user-select: none; padding: 3px 0; }}
  .attn-scroll {{ max-height: 240px; overflow: auto; margin-top: 4px; border-top: 1px solid #f0f1f3; }}
  .attn-item {{
    font-size: 12.5px;
    padding: 5px 2px;
    border-top: 1px solid #f0f1f3;
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    align-items: baseline;
    cursor: pointer;
  }}
  .attn-item:first-of-type {{ border-top: none; }}
  .attn-item:hover {{ background: #f3f4f6; }}

  .hists {{
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 12px;
    margin-bottom: 20px;
  }}
  @media (max-width: 820px) {{ .hists {{ grid-template-columns: 1fr; }} }}
  .hist-card {{
    border: 1px solid var(--border);
    border-radius: 6px;
    padding: 10px 12px;
    background: var(--bg);
  }}
  .hist-title {{ font-size: 12px; font-weight: 500; color: var(--text-2); margin-bottom: 4px; }}
  .hist-svg {{ width: 100%; height: auto; display: block; }}
  .hist-val {{ font-size: 10.5px; fill: var(--text-2); font-weight: 600; }}
  .hist-lbl {{ font-size: 10px; fill: var(--muted); }}

  section {{
    padding-top: 16px;
    margin-top: 20px;
    border-top: 1px solid var(--border);
  }}
  .sec-head {{
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: center;
    gap: 10px;
    margin-bottom: 10px;
  }}
  h2 {{ margin: 0; font-size: 15px; font-weight: 600; letter-spacing: -0.01em; color: var(--text); }}

  .toolbar {{ display: flex; flex-wrap: wrap; gap: 6px; align-items: center; margin-bottom: 8px; }}
  .controls {{ display: flex; flex-wrap: wrap; gap: 6px; align-items: center; }}
  .pill, .btn {{
    border: 1px solid var(--border);
    background: var(--bg);
    color: var(--text-2);
    border-radius: 4px;
    padding: 4px 10px;
    font-size: 12.5px;
    font-family: inherit;
    cursor: pointer;
    transition: background .12s, border-color .12s;
  }}
  .pill:hover, .btn:hover {{ background: var(--surface); border-color: #d1d5db; }}
  .pill.active, .btn.active {{
    background: var(--ink);
    color: #fff;
    border-color: var(--ink);
  }}
  input.search, select.pg {{
    border: 1px solid var(--border);
    border-radius: 4px;
    padding: 5px 9px;
    font-size: 12.5px;
    font-family: inherit;
    background: var(--bg);
    color: var(--text);
  }}
  input.search {{ min-width: 190px; }}
  input.search:focus, select.pg:focus {{ outline: none; border-color: #9ca3af; }}

  .tbl-wrap {{
    max-height: 480px;
    overflow: auto;
    border: 1px solid var(--border);
    border-radius: 6px;
  }}
  table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
  th, td {{
    padding: 8px 12px;
    border-bottom: 1px solid #f1f3f5;
    text-align: left;
    vertical-align: top;
  }}
  thead th {{
    position: sticky;
    top: 0;
    z-index: 2;
    font-size: 12px;
    font-weight: 500;
    color: var(--muted);
    background: var(--surface);
    border-bottom: 1px solid var(--border);
    white-space: nowrap;
    cursor: pointer;
    user-select: none;
  }}
  thead th:hover {{ color: var(--text); }}
  td.num, th.num {{ text-align: right; font-variant-numeric: tabular-nums; font-size: 13px; }}
  tr.clickable {{ cursor: pointer; }}
  tr.clickable:hover {{ background: #f9fafb; }}
  .pager {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    margin-top: 8px;
    font-size: 12.5px;
    color: var(--muted);
    gap: 8px;
    flex-wrap: wrap;
  }}

  .badge {{
    display: inline-block;
    padding: 1px 6px;
    border-radius: 3px;
    font-size: 11px;
    font-weight: 500;
    white-space: nowrap;
    border: 1px solid transparent;
  }}
  .badge-ok {{ background: var(--ok-bg); color: var(--ok-fg); border-color: var(--ok-bd); }}
  .badge-bad {{ background: var(--bad-bg); color: var(--bad-fg); border-color: var(--bad-bd); }}
  .badge-warn {{ background: var(--warn-bg); color: var(--warn-fg); border-color: var(--warn-bd); }}

  .hm-layout {{
    display: grid;
    grid-template-columns: auto minmax(320px, 1fr);
    gap: 20px;
    align-items: start;
  }}
  @media (max-width: 960px) {{ .hm-layout {{ grid-template-columns: 1fr; }} }}
  .hm-canvas-wrap {{
    overflow: auto;
    max-width: 680px;
    border: 1px solid var(--border);
    border-radius: 4px;
    background: #fff;
  }}
  #hmCanvas {{ display: block; cursor: crosshair; image-rendering: pixelated; }}
  .colorbar {{
    display: flex;
    align-items: center;
    gap: 8px;
    font-size: 12px;
    color: var(--muted);
    margin-top: 8px;
    font-variant-numeric: tabular-nums;
  }}
  .cb-bar {{
    width: 180px;
    height: 9px;
    border-radius: 2px;
    background: linear-gradient(to right, #ffffff, #dce6f2, #7ea4c9, #2c5282, #0f243d);
    border: 1px solid var(--border);
  }}
  .inspector {{
    border: 1px solid var(--border);
    border-radius: 6px;
    padding: 12px 14px;
    background: var(--surface);
    font-size: 12.5px;
  }}
  .inspector h3 {{ margin: 0 0 4px; font-size: 14px; font-weight: 600; display: flex; align-items: center; gap: 8px; flex-wrap: wrap; }}
  .inspector .ins-meta {{ color: var(--muted); font-size: 12px; margin-bottom: 10px; }}
  .inspector table {{ background: var(--bg); border: 1px solid var(--border); border-radius: 4px; overflow: hidden; }}
  .inspector th, .inspector td {{ padding: 5px 8px; font-size: 12px; }}
  .ins-exp {{ font-weight: 600; background: #f3f4f6; }}

  .tooltip {{
    position: fixed;
    pointer-events: none;
    background: rgba(17, 24, 39, 0.94);
    color: #fff;
    padding: 7px 10px;
    border-radius: 4px;
    font-size: 11.5px;
    line-height: 1.45;
    display: none;
    z-index: 50;
    max-width: 320px;
  }}

  .bar {{ display: flex; width: 130px; height: 7px; border-radius: 2px; overflow: hidden; background: #f1f5f9; }}
  .b-valid {{ background: #4b6b5c; }}
  .b-out {{ background: #cbd5e1; }}
  .b-lq {{ background: #d4a359; }}
  .b-amb {{ background: #c26d6d; }}
  .b-short {{ background: #94a3b8; }}
  .legend {{ display: flex; flex-wrap: wrap; gap: 10px; font-size: 11.5px; color: var(--muted); }}
  .legend span {{ display: inline-flex; align-items: center; gap: 4px; }}
  .dot {{ width: 9px; height: 9px; border-radius: 2px; display: inline-block; }}
  ul.limits {{ margin: 8px 0 0; padding-left: 18px; color: var(--muted); font-size: 12.5px; }}
  ul.limits li {{ margin-bottom: 2px; }}
</style>
</head>
<body>
<div class="wrap">
  <header>
    <h1>library-pair-check</h1>
    <div class="meta">v{} &middot; schema v{} &middot; {} &middot; {} reads ({}) in {} ({} threads)</div>
  </header>

  <div class="kpis">
    <div class="kpi" onclick="setResFilter('all')"><div class="label">Total Samples</div><div class="val">{}</div></div>
    <div class="kpi ok" onclick="setResFilter('all')"><div class="label">OK (Expected Supported)</div><div class="val">{}</div></div>
    <div class="kpi bad" onclick="setResFilter('mismatch')"><div class="label">Suspected Mismatch</div><div class="val">{}</div></div>
    <div class="kpi warn" onclick="setResFilter('unresolved')"><div class="label">Unresolved / Missing</div><div class="val">{}</div></div>
    <div class="kpi" onclick="setResFilter('log')"><div class="label">Log Cosine Disagrees</div><div class="val">{}</div></div>
  </div>"#,
        escape_html(report.tool_version),
        report.schema_version,
        escape_html(mode_label),
        format_reads(report.timings.scanned_records),
        format_commas(report.timings.scanned_records),
        format_duration(report.timings.total_seconds),
        report.timings.threads,
        format_commas(report.summary.total_samples as u64),
        format_commas(report.summary.expected_pair_supported as u64),
        format_commas(report.summary.suspected_cross_sample_pairing as u64),
        format_commas(unresolved as u64),
        format_commas(log_disagree_count as u64),
    );

    if !attention_rows.is_empty() {
        let mismatch_n = attention_rows.iter().filter(|r| r.is_mismatch).count();
        let missing_n = attention_rows
            .iter()
            .filter(|r| r.assessment == "MISSING")
            .count();
        let unresolved_n = attention_rows.len() - mismatch_n - missing_n;
        let mut counts = Vec::new();
        if mismatch_n > 0 {
            counts.push(format!("{mismatch_n} mismatch"));
        }
        if missing_n > 0 {
            counts.push(format!("{missing_n} missing"));
        }
        if unresolved_n > 0 {
            counts.push(format!("{unresolved_n} unresolved"));
        }
        let breakdown = counts.join(" · ");
        let total_attn = attention_rows.len();
        if total_attn > 5 {
            let _ = writeln!(
                html,
                "  <div class=\"attn\">\n    <div class=\"attn-head\"><h2>Needs Attention ({total_attn} sample(s)) <span class=\"meta\" style=\"font-weight:400\">&middot; {breakdown}</span></h2><button class=\"btn\" onclick=\"jumpNonOk()\">View all {total_attn} in table</button></div>"
            );
        } else {
            let _ = writeln!(
                html,
                "  <div class=\"attn\">\n    <div class=\"attn-head\"><h2>Needs Attention ({total_attn} sample(s))</h2></div>"
            );
        }
        let write_attn_item = |out: &mut String, row: &ResultRow<'_>| {
            let badge_cls = if row.is_mismatch {
                "badge-bad"
            } else {
                "badge-warn"
            };
            let _ = writeln!(
                out,
                "    <div class=\"attn-item\" data-inspect-sample=\"{}\"><strong style=\"font-weight:600\">{}</strong> <span class=\"badge {}\">{}</span> <span>expected={} &rarr; preferred={}</span> <span class=\"meta\">{}</span></div>",
                escape_html(row.sample),
                escape_html(row.sample),
                badge_cls,
                row.assessment,
                escape_html(row.expected),
                escape_html(row.preferred),
                escape_html(&row.warnings),
            );
        };
        for row in attention_rows.iter().take(5) {
            write_attn_item(&mut html, row);
        }
        if total_attn > 5 {
            let folded = (total_attn - 5).min(200);
            let _ = writeln!(
                html,
                "    <details class=\"attn-more\"><summary>Show {folded} more non-OK sample(s)</summary><div class=\"attn-scroll\">"
            );
            for row in attention_rows.iter().skip(5).take(200) {
                write_attn_item(&mut html, row);
            }
            html.push_str("    </div></details>\n");
            if total_attn > 205 {
                let _ = writeln!(
                    html,
                    "    <div class=\"meta\" style=\"margin-top:4px\">... and {} more (click \"View all {total_attn} in table\").</div>",
                    total_attn - 205
                );
            }
        }
        html.push_str("  </div>\n");
    }

    let _ = writeln!(
        html,
        "  <div class=\"hists\">\n    {}\n    {}\n    {}\n  </div>",
        render_svg_histogram(
            "Expected Pair Count Cosine",
            &cos_labels,
            &cos_counts,
            "#475569"
        ),
        render_svg_histogram(
            "Leader Ratio (S1 / S2)",
            &ratio_labels,
            &ratio_counts,
            "#475569"
        ),
        render_svg_histogram(
            "Library Valid Read %",
            &valid_labels,
            &valid_counts,
            "#475569"
        ),
    );

    let _ = writeln!(
        html,
        r#"  <section id="resultsSection">
    <div class="sec-head">
      <h2>Sample Pairing Results</h2>
      <div class="controls">
        <input type="search" class="search" id="resSearch" placeholder="Search sample or oligo...">
        <select class="pg" id="resPageSize"><option value="50" selected>50 / page</option><option value="100">100 / page</option><option value="0">All</option></select>
      </div>
    </div>
    <div class="toolbar" id="resFilters"></div>
    <div class="tbl-wrap">
      <table>
        <thead>
          <tr>
            <th data-rsort="sample">Sample</th>
            <th data-rsort="assessment">Assessment</th>
            <th data-rsort="expected">Expected</th>
            <th data-rsort="preferred">Preferred</th>
            <th class="num" data-rsort="exp_cos">ExpCos</th>
            <th class="num" data-rsort="pref_cos">PrefCos</th>
            <th class="num" data-rsort="ratio">Ratio</th>
            <th data-rsort="topology">Topology</th>
            <th data-rsort="warnings">Warnings / Notes</th>
          </tr>
        </thead>
        <tbody id="resBody"></tbody>
      </table>
    </div>
    <div class="pager" id="resPager"></div>
  </section>

  <section id="heatmapSection">
    <div class="sec-head">
      <h2>Pairwise Matrix Heatmap</h2>
      <div class="controls">
        <div class="controls" id="metricBtns">
          <button class="btn active" data-metric="cc">count_cosine</button>
          <button class="btn" data-metric="lc">log_count_cosine</button>
          <button class="btn" data-metric="rc">cdna_read_coverage</button>
          <button class="btn" data-metric="jc">top_10k_jaccard</button>
        </div>
        <select class="pg" id="scaleMode">
          <option value="auto" selected>Scale: Auto (Adaptive)</option>
          <option value="row">Scale: Row P5–Max</option>
          <option value="fixed">Scale: Fixed [0, 1]</option>
        </select>
      </div>
    </div>
    <div class="meta" id="hmSub" style="margin-bottom:10px">Rows = cDNA, Columns = oligo. Hover to inspect; click any cell or sample row to view Top-15 candidates.</div>
    <div class="hm-layout">
      <div>
        <div class="hm-canvas-wrap"><canvas id="hmCanvas"></canvas></div>
        <div class="colorbar">
          <span id="cbMin">0.00</span>
          <div class="cb-bar"></div>
          <span id="cbMax">1.00</span>
          <span id="cbNote" class="meta" style="margin-left:4px"></span>
        </div>
      </div>
      <div class="inspector" id="inspector"></div>
    </div>
  </section>

  <section>
    <div class="sec-head">
      <h2>Library QC Summary</h2>
      <div class="controls">
        <input type="search" class="search" id="libSearch" placeholder="Search library...">
        <select class="pg" id="libPageSize"><option value="50" selected>50 / page</option><option value="100">100 / page</option><option value="0">All</option></select>
      </div>
    </div>
    <div class="toolbar" style="justify-content:space-between">
      <div class="controls" id="libFilters"></div>
      <div class="legend">
        <span><i class="dot b-valid"></i>Valid</span>
        <span><i class="dot b-out"></i>Outside whitelist</span>
        <span><i class="dot b-lq"></i>Low quality</span>
        <span><i class="dot b-amb"></i>Ambiguous</span>
        <span><i class="dot b-short"></i>Too short</span>
      </div>
    </div>
    <div class="tbl-wrap">
      <table>
        <thead>
          <tr>
            <th data-lsort="name">Library</th>
            <th data-lsort="role">Role</th>
            <th class="num" data-lsort="scanned">Scanned Reads</th>
            <th class="num" data-lsort="valid_pct">Valid %</th>
            <th class="num" data-lsort="observed">Observed BCs</th>
            <th class="num" data-lsort="supported">Supported BCs</th>
            <th class="num" data-lsort="effective">Effective BCs</th>
            <th>Read Breakdown</th>
          </tr>
        </thead>
        <tbody id="libBody"></tbody>
      </table>
    </div>
    <div class="pager" id="libPager"></div>
  </section>

  <section>
    <h2>Settings &amp; Limitations</h2>
    <div class="meta">reads_per_file={} (0 = all) &middot; min_support={} &middot; whitelist_segments={}</div>
    <ul class="limits">"#,
        report.settings.reads_per_file, report.settings.min_support, report.whitelist_segments,
    );
    for lim in &report.limitations {
        let _ = writeln!(html, "      <li>{}</li>", escape_html(lim));
    }
    let _ = writeln!(
        html,
        r#"    </ul>
  </section>
</div>
<div class="tooltip" id="tip"></div>
<script>
const DATA = {payload_json};
const RESULTS = {results_json};
const LIBS = {libs_json};

function esc(s) {{
  return String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}}
function fmtInt(n) {{ return Number(n).toLocaleString(); }}
function b64ToBytes(b64) {{
  const bin = atob(b64);
  const out = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
  return out;
}}
function decodeU16(b64) {{
  const bytes = b64ToBytes(b64);
  const view = new DataView(bytes.buffer);
  const arr = new Uint16Array(bytes.byteLength / 2);
  for (let i = 0; i < arr.length; i++) arr[i] = view.getUint16(i * 2, true);
  return arr;
}}
function decodeU32(b64) {{
  const bytes = b64ToBytes(b64);
  const view = new DataView(bytes.buffer);
  const arr = new Uint32Array(bytes.byteLength / 4);
  for (let i = 0; i < arr.length; i++) arr[i] = view.getUint32(i * 4, true);
  return arr;
}}
const METRICS = {{
  cc: decodeU16(DATA.cc),
  lc: decodeU16(DATA.lc),
  rc: decodeU16(DATA.rc),
  jc: decodeU16(DATA.jc),
}};
const SHARED = decodeU32(DATA.sb);
const N_ROWS = DATA.cdnas.length;
const N_COLS = DATA.oligos.length;
const RES_BY_SAMPLE = new Map(RESULTS.map(r => [r.sample, r]));
function getVal(metric, idx) {{
  const raw = METRICS[metric][idx];
  return raw === 65535 ? null : raw / 10000;
}}

// --- Results Table ---
let resFilter = 'all', resSearch = '', resSortKey = '_default', resSortAsc = true, resPage = 1, resPageSize = 50;
const resCounts = {{
  all: RESULTS.length,
  non_ok: RESULTS.filter(r => r.is_non_ok).length,
  mismatch: RESULTS.filter(r => r.is_mismatch).length,
  unresolved: RESULTS.filter(r => r.is_unresolved).length,
  log: RESULTS.filter(r => r.log_disagrees).length,
  low_ratio: RESULTS.filter(r => r.ratio !== null && r.ratio < 3.0).length,
  warn: RESULTS.filter(r => r.has_warning).length,
}};
const RES_PILLS = [
  ['all', 'All'], ['non_ok', 'Non-OK'], ['mismatch', 'Mismatch'],
  ['unresolved', 'Unresolved'], ['log', 'Log Disagrees'], ['low_ratio', 'Low Ratio (<3x)'], ['warn', 'All Warnings'],
];
function setResFilter(f) {{ resFilter = f; resPage = 1; renderResFilters(); renderResTable(); }}
function jumpNonOk() {{ setResFilter('non_ok'); document.getElementById('resultsSection').scrollIntoView({{ behavior: 'smooth', block: 'start' }}); }}
function renderResFilters() {{
  document.getElementById('resFilters').innerHTML = RES_PILLS.map(([k, lbl]) =>
    `<button class="pill ${{resFilter===k?'active':''}}" onclick="setResFilter('${{k}}')">${{lbl}} (${{resCounts[k]}})</button>`
  ).join('');
}}
function cmpOpt(a, b, asc) {{
  if (a === null && b === null) return 0;
  if (a === null) return 1;
  if (b === null) return -1;
  return asc ? (a < b ? -1 : a > b ? 1 : 0) : (a > b ? -1 : a < b ? 1 : 0);
}}
function badgeCls(a) {{
  return a === 'OK' ? 'badge-ok' : (a === 'SUSPECTED_MISMATCH' ? 'badge-bad' : 'badge-warn');
}}
function renderResTable() {{
  const q = resSearch.trim().toLowerCase();
  let rows = RESULTS.filter(r => {{
    if (resFilter === 'non_ok' && !r.is_non_ok) return false;
    if (resFilter === 'mismatch' && !r.is_mismatch) return false;
    if (resFilter === 'unresolved' && !r.is_unresolved) return false;
    if (resFilter === 'log' && !r.log_disagrees) return false;
    if (resFilter === 'low_ratio' && !(r.ratio !== null && r.ratio < 3.0)) return false;
    if (resFilter === 'warn' && !r.has_warning) return false;
    if (q && !r.sample.toLowerCase().includes(q) && !r.preferred.toLowerCase().includes(q)) return false;
    return true;
  }});
  rows.sort((a, b) => {{
    if (resSortKey === '_default') {{
      if (a.is_non_ok !== b.is_non_ok) return a.is_non_ok ? -1 : 1;
      return a.sample.localeCompare(b.sample);
    }}
    if (resSortKey === 'exp_cos' || resSortKey === 'pref_cos' || resSortKey === 'ratio') {{
      return cmpOpt(a[resSortKey], b[resSortKey], resSortAsc);
    }}
    const sa = String(a[resSortKey]), sb = String(b[resSortKey]);
    return resSortAsc ? sa.localeCompare(sb) : sb.localeCompare(sa);
  }});
  const total = rows.length;
  const pageRows = resPageSize === 0 ? rows : rows.slice((resPage - 1) * resPageSize, resPage * resPageSize);
  document.getElementById('resBody').innerHTML = pageRows.map(r => {{
    const exp = r.exp_cos === null ? '-' : r.exp_cos.toFixed(3);
    const pref = r.pref_cos === null ? '-' : r.pref_cos.toFixed(3);
    const rat = r.ratio !== null ? r.ratio.toFixed(1) + 'x' : (r.ratio_only ? 'only' : '-');
    return `<tr class="clickable" data-inspect-sample="${{esc(r.sample)}}"><td>${{esc(r.sample)}}</td><td><span class="badge ${{badgeCls(r.assessment)}}">${{r.assessment}}</span></td><td>${{esc(r.expected)}}</td><td>${{esc(r.preferred)}}</td><td class="num">${{exp}}</td><td class="num">${{pref}}</td><td class="num">${{rat}}</td><td>${{esc(r.topology)}}</td><td style="font-size:12px;color:#4b5563">${{esc(r.warnings)}}</td></tr>`;
  }}).join('');
  renderPager('resPager', total, resPage, resPageSize, p => {{ resPage = p; renderResTable(); }});
}}
function renderPager(id, total, page, size, onPage) {{
  const el = document.getElementById(id);
  if (size === 0 || total <= size) {{
    el.innerHTML = `<span>Showing ${{total}} row(s)</span>`;
    return;
  }}
  const pages = Math.max(1, Math.ceil(total / size));
  const cur = Math.min(page, pages);
  const start = (cur - 1) * size + 1;
  const end = Math.min(total, cur * size);
  el.innerHTML = `<span>Showing ${{start}}-${{end}} of ${{total}}</span><div class="controls"><button class="btn" ${{cur<=1?'disabled':''}} id="${{id}}Prev">Prev</button><span>Page ${{cur}}/${{pages}}</span><button class="btn" ${{cur>=pages?'disabled':''}} id="${{id}}Next">Next</button></div>`;
  const prev = document.getElementById(id + 'Prev');
  const next = document.getElementById(id + 'Next');
  if (prev) prev.onclick = () => onPage(cur - 1);
  if (next) next.onclick = () => onPage(cur + 1);
}}
document.getElementById('resSearch').addEventListener('input', e => {{ resSearch = e.target.value; resPage = 1; renderResTable(); }});
document.getElementById('resPageSize').addEventListener('change', e => {{ resPageSize = Number(e.target.value); resPage = 1; renderResTable(); }});
document.querySelectorAll('th[data-rsort]').forEach(th => th.addEventListener('click', () => {{
  const k = th.dataset.rsort;
  if (resSortKey === k) resSortAsc = !resSortAsc; else {{ resSortKey = k; resSortAsc = k === 'sample' || k === 'expected'; }}
  renderResTable();
}}));

// --- Library QC Table ---
let libFilter = 'all', libSearch = '', libSortKey = 'name', libSortAsc = true, libPage = 1, libPageSize = 50;
const libCounts = {{
  all: LIBS.length,
  low_sup: LIBS.filter(l => l.supported < 100).length,
  low_val: LIBS.filter(l => l.valid_pct < 70).length,
}};
function setLibFilter(f) {{ libFilter = f; libPage = 1; renderLibFilters(); renderLibTable(); }}
function renderLibFilters() {{
  document.getElementById('libFilters').innerHTML = [
    ['all', 'All'], ['low_sup', 'Low Support (<100)'], ['low_val', 'Low Valid (<70%)']
  ].map(([k, lbl]) => `<button class="pill ${{libFilter===k?'active':''}}" onclick="setLibFilter('${{k}}')">${{lbl}} (${{libCounts[k]}})</button>`).join('');
}}
function renderLibTable() {{
  const q = libSearch.trim().toLowerCase();
  let rows = LIBS.filter(l => {{
    if (libFilter === 'low_sup' && l.supported >= 100) return false;
    if (libFilter === 'low_val' && l.valid_pct >= 70) return false;
    if (q && !l.name.toLowerCase().includes(q)) return false;
    return true;
  }});
  rows.sort((a, b) => {{
    if (['scanned','valid_pct','observed','supported','effective'].includes(libSortKey)) {{
      return cmpOpt(a[libSortKey], b[libSortKey], libSortAsc);
    }}
    return libSortAsc ? String(a[libSortKey]).localeCompare(String(b[libSortKey])) : String(b[libSortKey]).localeCompare(String(a[libSortKey]));
  }});
  const total = rows.length;
  const pageRows = libPageSize === 0 ? rows : rows.slice((libPage - 1) * libPageSize, libPage * libPageSize);
  document.getElementById('libBody').innerHTML = pageRows.map(l => {{
    const eff = l.effective === null ? '-' : l.effective.toFixed(1);
    const bar = `<div class="bar" title="valid ${{l.valid_pct.toFixed(1)}}%, outside ${{l.outside_pct.toFixed(1)}}%, lowQ ${{l.lowq_pct.toFixed(1)}}%, ambig ${{l.ambig_pct.toFixed(1)}}%, short ${{l.short_pct.toFixed(1)}}%"><div class="b-valid" style="width:${{l.valid_pct.toFixed(2)}}%"></div><div class="b-out" style="width:${{l.outside_pct.toFixed(2)}}%"></div><div class="b-lq" style="width:${{l.lowq_pct.toFixed(2)}}%"></div><div class="b-amb" style="width:${{l.ambig_pct.toFixed(2)}}%"></div><div class="b-short" style="width:${{l.short_pct.toFixed(2)}}%"></div></div>`;
    return `<tr><td>${{esc(l.name)}}</td><td>${{esc(l.role)}}</td><td class="num">${{fmtInt(l.scanned)}}</td><td class="num">${{l.valid_pct.toFixed(1)}}%</td><td class="num">${{fmtInt(l.observed)}}</td><td class="num">${{fmtInt(l.supported)}}</td><td class="num">${{eff}}</td><td>${{bar}}</td></tr>`;
  }}).join('');
  renderPager('libPager', total, libPage, libPageSize, p => {{ libPage = p; renderLibTable(); }});
}}
document.getElementById('libSearch').addEventListener('input', e => {{ libSearch = e.target.value; libPage = 1; renderLibTable(); }});
document.getElementById('libPageSize').addEventListener('change', e => {{ libPageSize = Number(e.target.value); libPage = 1; renderLibTable(); }});
document.querySelectorAll('th[data-lsort]').forEach(th => th.addEventListener('click', () => {{
  const k = th.dataset.lsort;
  if (libSortKey === k) libSortAsc = !libSortAsc; else {{ libSortKey = k; libSortAsc = k === 'name' || k === 'role'; }}
  renderLibTable();
}}));

// --- Canvas Heatmap & Inspector ---
let currentMetric = 'cc', scaleMode = 'auto', hmCellPx = 1, hmOffsetX = 0, hmOffsetY = 0, hmDpr = 1, inspectedIdx = 0;
const canvas = document.getElementById('hmCanvas');
const ctx = canvas.getContext('2d');
const tip = document.getElementById('tip');
const hmSub = document.getElementById('hmSub');
if (hmSub && N_COLS > 0 && N_COLS <= 15) {{
  hmSub.textContent = `Rows = cDNA, Columns = oligo. Hover to inspect; click any cell or sample row to view all ${{N_COLS}} candidates.`;
}}
const STOPS = [[255,255,255],[220,230,242],[126,164,201],[44,82,130],[15,36,61]];
function paletteRGB(t) {{
  const x = Math.max(0, Math.min(1, t)) * (STOPS.length - 1);
  const i = Math.min(STOPS.length - 2, Math.floor(x));
  const f = x - i;
  const a = STOPS[i], b = STOPS[i + 1];
  return [
    Math.round(a[0] + (b[0] - a[0]) * f),
    Math.round(a[1] + (b[1] - a[1]) * f),
    Math.round(a[2] + (b[2] - a[2]) * f),
  ];
}}
function fmtBound(v, refMax) {{
  return refMax < 0.25 ? v.toFixed(3) : v.toFixed(2);
}}
function computeGlobalScale() {{
  if (scaleMode === 'fixed') return [0.0, 1.0, ''];
  const arr = METRICS[currentMetric];
  const hist = new Uint32Array(10001);
  let validCount = 0;
  let absMin = 10000, absMax = 0;
  const rowMaxs = [];
  for (let r = 0; r < N_ROWS; r++) {{
    let rMax = -1;
    const base = r * N_COLS;
    for (let c = 0; c < N_COLS; c++) {{
      const raw = arr[base + c];
      if (raw !== 65535) {{
        hist[raw]++;
        validCount++;
        if (raw < absMin) absMin = raw;
        if (raw > absMax) absMax = raw;
        if (raw > rMax) rMax = raw;
      }}
    }}
    if (rMax >= 0) rowMaxs.push(rMax / 10000);
  }}
  if (validCount === 0) return [0.0, 1.0, ''];
  let gMin = absMin / 10000;
  let loLabel = 'min';
  if (validCount >= 25) {{
    const target = Math.floor((validCount - 1) * 0.05);
    let cum = 0;
    for (let b = 0; b <= 10000; b++) {{
      cum += hist[b];
      if (cum > target) {{ gMin = b / 10000; break; }}
    }}
    loLabel = 'P5';
  }}
  let gMax = absMax / 10000;
  let hiLabel = 'max';
  if (rowMaxs.length >= 10) {{
    rowMaxs.sort((a, b) => a - b);
    gMax = rowMaxs[Math.floor((rowMaxs.length - 1) * 0.98)];
    hiLabel = 'P98 row max';
  }}
  if (gMax <= gMin) {{
    gMin = absMin / 10000;
    gMax = Math.max(absMax / 10000, gMin + 1e-4);
    loLabel = 'min';
    hiLabel = 'max';
  }}
  return [gMin, gMax, `(${{loLabel}}–${{hiLabel}})`];
}}
function renderHeatmap() {{
  if (N_ROWS === 0 || N_COLS === 0) return;
  const small = N_ROWS <= 28 && N_COLS <= 28;
  const [gMin, gMax, scaleNote] = computeGlobalScale();
  const rowMin = new Float64Array(N_ROWS);
  const rowMax = new Float64Array(N_ROWS);
  if (scaleMode === 'row') {{
    for (let r = 0; r < N_ROWS; r++) {{
      const vals = [];
      for (let c = 0; c < N_COLS; c++) {{
        const v = getVal(currentMetric, r * N_COLS + c);
        if (v !== null) vals.push(v);
      }}
      if (vals.length === 0) {{
        rowMin[r] = 0; rowMax[r] = 1;
      }} else {{
        vals.sort((a, b) => a - b);
        const lo = vals.length >= 20 ? vals[Math.floor((vals.length - 1) * 0.05)] : vals[0];
        const hi = vals[vals.length - 1];
        rowMin[r] = lo;
        rowMax[r] = hi > lo ? hi : lo + 1e-4;
      }}
    }}
    document.getElementById('cbMin').textContent = 'row p5';
    document.getElementById('cbMax').textContent = 'row max';
    document.getElementById('cbNote').textContent = '(per-row normalized)';
  }} else {{
    document.getElementById('cbMin').textContent = fmtBound(gMin, gMax);
    document.getElementById('cbMax').textContent = fmtBound(gMax, gMax);
    document.getElementById('cbNote').textContent = scaleNote;
  }}
  if (small) {{
    hmDpr = Math.min(window.devicePixelRatio || 1, 2);
    hmCellPx = Math.max(28, Math.min(60, Math.floor(460 / Math.max(N_ROWS, N_COLS))));
    const lblFont = '12px "Helvetica Neue", -apple-system, BlinkMacSystemFont, "Segoe UI", Arial, sans-serif';
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.font = lblFont;
    const rowLabels = DATA.cdnas.map(s => s.length > 24 ? s.slice(0, 23) + '…' : s);
    const colLabels = DATA.oligos.map(s => s.length > 24 ? s.slice(0, 23) + '…' : s);
    let maxRowW = 0, maxColW = 0;
    for (const lbl of rowLabels) maxRowW = Math.max(maxRowW, ctx.measureText(lbl).width);
    for (const lbl of colLabels) maxColW = Math.max(maxColW, ctx.measureText(lbl).width);
    hmOffsetX = Math.ceil(maxRowW) + 14;
    hmOffsetY = Math.ceil(maxColW * 0.72) + 14;
    const padR = Math.max(12, Math.ceil(maxColW * 0.72) + 10 - hmCellPx * 0.5);
    const logicalW = hmOffsetX + N_COLS * hmCellPx + padR;
    const logicalH = hmOffsetY + N_ROWS * hmCellPx + 8;
    canvas.width = Math.round(logicalW * hmDpr);
    canvas.height = Math.round(logicalH * hmDpr);
    canvas.style.width = logicalW + 'px';
    canvas.style.height = logicalH + 'px';
    ctx.setTransform(hmDpr, 0, 0, hmDpr, 0, 0);
    ctx.clearRect(0, 0, logicalW, logicalH);
    ctx.font = lblFont;
    ctx.fillStyle = '#4b5563';
    ctx.textBaseline = 'middle';
    for (let c = 0; c < N_COLS; c++) {{
      ctx.save();
      ctx.translate(hmOffsetX + c * hmCellPx + hmCellPx / 2, hmOffsetY - 6);
      ctx.rotate(-Math.PI / 4);
      ctx.textAlign = 'left';
      ctx.fillText(colLabels[c], 0, 0);
      ctx.restore();
    }}
    const valFont = '11.5px "Helvetica Neue", -apple-system, BlinkMacSystemFont, "Segoe UI", Arial, sans-serif';
    for (let r = 0; r < N_ROWS; r++) {{
      ctx.font = lblFont;
      ctx.textAlign = 'right';
      ctx.fillStyle = '#4b5563';
      ctx.fillText(rowLabels[r], hmOffsetX - 8, hmOffsetY + r * hmCellPx + hmCellPx / 2);
      const lo = scaleMode === 'row' ? rowMin[r] : gMin;
      const span = Math.max((scaleMode === 'row' ? rowMax[r] : gMax) - lo, 1e-6);
      for (let c = 0; c < N_COLS; c++) {{
        const v = getVal(currentMetric, r * N_COLS + c);
        const x = hmOffsetX + c * hmCellPx, y = hmOffsetY + r * hmCellPx;
        const norm = v === null ? 0 : Math.max(0, Math.min(1, (v - lo) / span));
        if (v === null) {{
          ctx.fillStyle = '#f3f4f6';
        }} else {{
          const [rr, gg, bb] = paletteRGB(norm);
          ctx.fillStyle = `rgb(${{rr}},${{gg}},${{bb}})`;
        }}
        ctx.fillRect(x + 1, y + 1, hmCellPx - 2, hmCellPx - 2);
        if (DATA.cdnas[r] === DATA.oligos[c]) {{
          ctx.strokeStyle = '#111827';
          ctx.lineWidth = 1.25;
          ctx.strokeRect(x + 1.5, y + 1.5, hmCellPx - 3, hmCellPx - 3);
        }}
        if (hmCellPx >= 32 && v !== null) {{
          ctx.font = valFont;
          ctx.textAlign = 'center';
          ctx.fillStyle = norm > 0.55 ? '#fff' : '#111827';
          const txt = (gMax < 0.25 && hmCellPx >= 42) ? v.toFixed(3) : v.toFixed(2);
          ctx.fillText(txt, x + hmCellPx / 2, y + hmCellPx / 2);
        }}
      }}
    }}
  }} else {{
    hmDpr = 1;
    hmOffsetX = 0; hmOffsetY = 0;
    hmCellPx = Math.max(1, Math.min(6, Math.floor(664 / Math.max(N_ROWS, N_COLS))));
    const w = N_COLS * hmCellPx, h = N_ROWS * hmCellPx;
    canvas.width = w; canvas.height = h;
    canvas.style.width = '';
    canvas.style.height = '';
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    const img = ctx.createImageData(w, h);
    const px = img.data;
    for (let r = 0; r < N_ROWS; r++) {{
      const lo = scaleMode === 'row' ? rowMin[r] : gMin;
      const span = Math.max((scaleMode === 'row' ? rowMax[r] : gMax) - lo, 1e-6);
      for (let c = 0; c < N_COLS; c++) {{
        const v = getVal(currentMetric, r * N_COLS + c);
        const [rr, gg, bb] = v === null ? [243, 244, 246] : paletteRGB((v - lo) / span);
        for (let dy = 0; dy < hmCellPx; dy++) {{
          const rowOff = ((r * hmCellPx + dy) * w + c * hmCellPx) * 4;
          for (let dx = 0; dx < hmCellPx; dx++) {{
            const p = rowOff + dx * 4;
            px[p] = rr; px[p + 1] = gg; px[p + 2] = bb; px[p + 3] = 255;
          }}
        }}
      }}
    }}
    ctx.putImageData(img, 0, 0);
  }}
}}
function inspectRow(rIdx) {{
  if (rIdx < 0 || rIdx >= N_ROWS) return;
  inspectedIdx = rIdx;
  const cdna = DATA.cdnas[rIdx];
  const res = RES_BY_SAMPLE.get(cdna);
  const list = [];
  for (let c = 0; c < N_COLS; c++) {{
    const idx = rIdx * N_COLS + c;
    list.push({{ oligo: DATA.oligos[c], val: getVal(currentMetric, idx), cc: getVal('cc', idx), lc: getVal('lc', idx), sb: SHARED[idx], exp: cdna === DATA.oligos[c] }});
  }}
  list.sort((a, b) => (b.val ?? -1) - (a.val ?? -1));
  const limit = Math.min(15, N_COLS);
  const top = list.slice(0, limit);
  const f4 = v => v === null ? 'NA' : v.toFixed(4);
  const badge = res ? `<span class="badge ${{badgeCls(res.assessment)}}">${{res.assessment}}</span>` : '';
  const candLbl = N_COLS <= 15 ? `All ${{N_COLS}} candidates` : `Top ${{limit}} candidates`;
  const summary = res
    ? `${{candLbl}} &middot; expected=${{esc(res.expected)}} &middot; preferred=${{esc(res.preferred)}} &middot; ratio=${{res.ratio !== null ? res.ratio.toFixed(1) + 'x' : (res.ratio_only ? 'only' : '-')}}`
    : candLbl;
  document.getElementById('inspector').innerHTML = `<h3>${{esc(cdna)}} ${{badge}}</h3><div class="ins-meta">${{summary}}</div><table><thead><tr><th>Oligo</th><th class="num">Shared</th><th class="num">count_cos</th><th class="num">log_cos</th></tr></thead><tbody>${{top.map(x => `<tr class="${{x.exp?'ins-exp':''}}"><td>${{esc(x.oligo)}}${{x.exp?' (exp)':''}}</td><td class="num">${{fmtInt(x.sb)}}</td><td class="num">${{f4(x.cc)}}</td><td class="num">${{f4(x.lc)}}</td></tr>`).join('')}}</tbody></table><div class="meta" style="margin-top:8px">Sorted by active heatmap metric (${{currentMetric}}). Click any cell or table row to switch.</div>`;
}}
function inspectSample(name) {{
  const rIdx = DATA.cdnas.indexOf(name);
  if (rIdx >= 0) {{
    inspectRow(rIdx);
    document.getElementById('inspector').scrollIntoView({{ behavior: 'smooth', block: 'nearest' }});
  }}
}}
document.addEventListener('click', event => {{
  const target = event.target.closest('[data-inspect-sample]');
  if (target) inspectSample(target.dataset.inspectSample);
}});
function canvasCellAt(e) {{
  const rect = canvas.getBoundingClientRect();
  const x = (e.clientX - rect.left) * ((canvas.width / hmDpr) / rect.width) - hmOffsetX;
  const y = (e.clientY - rect.top) * ((canvas.height / hmDpr) / rect.height) - hmOffsetY;
  const c = Math.floor(x / hmCellPx), r = Math.floor(y / hmCellPx);
  if (r < 0 || r >= N_ROWS || c < 0 || c >= N_COLS) return null;
  return [r, c];
}}
canvas.addEventListener('mousemove', e => {{
  const pos = canvasCellAt(e);
  if (!pos) {{ tip.style.display = 'none'; return; }}
  const [r, c] = pos;
  const idx = r * N_COLS + c;
  const f4 = v => v === null ? 'NA' : v.toFixed(4);
  const expTag = DATA.cdnas[r] === DATA.oligos[c] ? ' (expected)' : '';
  tip.innerHTML = `<strong>${{esc(DATA.cdnas[r])}} &harr; ${{esc(DATA.oligos[c])}}${{expTag}}</strong><br>shared: ${{fmtInt(SHARED[idx])}}<br>count_cosine: ${{f4(getVal('cc', idx))}}<br>log_cosine: ${{f4(getVal('lc', idx))}}<br>read_cov: ${{f4(getVal('rc', idx))}}<br>top_10k_jaccard: ${{f4(getVal('jc', idx))}}`;
  tip.style.display = 'block';
  tip.style.left = (e.clientX + 12) + 'px';
  tip.style.top = (e.clientY + 12) + 'px';
}});
canvas.addEventListener('mouseleave', () => {{ tip.style.display = 'none'; }});
canvas.addEventListener('click', e => {{
  const pos = canvasCellAt(e);
  if (pos) inspectRow(pos[0]);
}});
document.getElementById('metricBtns').addEventListener('click', e => {{
  if (!e.target.dataset.metric) return;
  currentMetric = e.target.dataset.metric;
  document.querySelectorAll('#metricBtns .btn').forEach(b => b.classList.toggle('active', b === e.target));
  renderHeatmap();
  inspectRow(inspectedIdx);
}});
document.getElementById('scaleMode').addEventListener('change', e => {{
  scaleMode = e.target.value;
  renderHeatmap();
}});

renderResFilters();
renderResTable();
renderLibFilters();
renderLibTable();
renderHeatmap();
const initSample = RESULTS.find(r => r.preferred !== '-');
const initIdx = initSample ? Math.max(0, DATA.cdnas.indexOf(initSample.sample)) : 0;
inspectRow(initIdx);
</script>
</body>
</html>"#
    );
    html
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formatting_and_base64_helpers_are_exact() {
        assert_eq!(base64_encode(b""), "");
        assert_eq!(base64_encode(b"f"), "Zg==");
        assert_eq!(base64_encode(b"fo"), "Zm8=");
        assert_eq!(base64_encode(b"foo"), "Zm9v");
        assert_eq!(format_reads(500), "500");
        assert_eq!(format_reads(1500), "1.5K");
        assert_eq!(format_reads(2_500_000), "2.50M");
        assert_eq!(format_reads(517_961_020_000), "517.96B");
        assert_eq!(format_duration(12.345), "12.35s");
        assert_eq!(format_duration(125.0), "2m 5.0s");
        assert_eq!(format_duration(20522.94), "5h 42m 3s");
        assert_eq!(format_commas(452452903), "452,452,903");
        assert_eq!(escape_script_json("</script>"), "\\u003c/script\\u003e");
    }

    #[test]
    fn attention_orders_mismatches_first_and_folds_overflow() {
        let make_result = |sample: &str, assessment: &'static str| crate::SampleResult {
            sample: sample.into(),
            cdna: format!("{sample}/cDNA"),
            expected_oligo: format!("{sample}/oligo"),
            preferred_oligo: None,
            status: "insufficient_data",
            assessment,
            count_cosine_margin: None,
            count_cosine_ratio: None,
            expected_pair_shared_barcodes: None,
            expected_pair_count_cosine: None,
            preferred_pair_shared_barcodes: None,
            preferred_pair_count_cosine: None,
            best_cross_sample_oligo: None,
            best_cross_sample_shared_barcodes: None,
            mutual_swap_with: None,
            shared_preferred_oligo_with: vec![],
            diagnostics: crate::Diagnostics {
                log_cosine_agrees: None,
                overlap_agrees: None,
                coverage_agrees: None,
                log_count_cosine_margin: None,
                coverage_margin: None,
                warnings: vec![],
            },
            expected_pair_baseline: None,
            preferred_pair_baseline: None,
            count_cosine_leader: None,
            count_cosine_leader_baseline: None,
            eligible_candidates: vec![],
            metric_leaders: std::collections::BTreeMap::new(),
            informative_metrics: vec![],
            ranking_basis: "descriptive_only",
        };
        let mut results: Vec<_> = (1..=6)
            .map(|i| make_result(&format!("U{i}"), "unresolved"))
            .collect();
        results.push(make_result("O'Brien", "suspected_cross_sample_pairing"));
        let report = Report {
            schema_version: crate::REPORT_SCHEMA_VERSION,
            tool_version: "1.0.0",
            method: "test",
            whitelist_segments: 1536,
            chemistry: None,
            read_order: None,
            summary: crate::Summary {
                total_samples: 7,
                expected_pair_supported: 0,
                suspected_cross_sample_pairing: 1,
                unresolved: 6,
                expected_candidate_missing: 0,
            },
            results,
            libraries: vec![],
            pairs: vec![],
            timings: crate::Timings {
                total_seconds: 1.0,
                discover_seconds: 0.1,
                scan_wall_seconds: 0.5,
                merge_seconds: 0.1,
                compare_seconds: 0.2,
                rank_seconds: 0.1,
                threads: 1,
                scanned_records: 100,
                records_per_second: 200.0,
                files: vec![],
            },
            settings: crate::profile::Settings {
                reads_per_file: 0,
                min_support: 3,
            },
            limitations: vec![],
        };
        let rendered = render(&report);
        assert!(rendered.contains("Needs Attention (7 sample(s))"));
        assert!(rendered.contains("1 mismatch · 6 unresolved"));
        assert!(rendered.contains("View all 7 in table"));
        assert!(rendered.contains("<details class=\"attn-more\">"));
        let m1_pos = rendered
            .find("data-inspect-sample=\"O&#39;Brien\"")
            .unwrap();
        assert!(!rendered.contains("onclick=\"inspectSample("));
        assert!(rendered.contains("inspectSample(target.dataset.inspectSample)"));
        let u1_pos = rendered.find("data-inspect-sample=\"U1\"").unwrap();
        assert!(
            m1_pos < u1_pos,
            "SUSPECTED_MISMATCH should appear before UNRESOLVED"
        );

        let mut small = report;
        small.results.truncate(3);
        let small_rendered = render(&small);
        assert!(!small_rendered.contains("<details class=\"attn-more\">"));
    }
}
