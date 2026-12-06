"""
core-typer report: a self-contained HTML QC report over one or more
core-typer output directories.

  core-typer report OUTDIR [OUTDIR ...] -o report.html

A directory that isn't itself a core-typer output directory is searched one
level down, so `core-typer report results/` works on a folder of runs.

The report has a batch overview (one row per sample, sortable, with batch
outliers marked) and a per-sample section (charts drawn for the selected
sample): locus outcomes, copy-number distribution, genome-wide minor-base
fraction (a contamination check) and a conflict map. Charts with skewed
counts have a linear/log toggle. Everything - data, styles, script - is
embedded in the one file; it needs no network access.
"""
import argparse
import csv
import datetime
import html
import json
import logging
import os
import statistics
import sys

from . import __version__
from . import read_evidence

logger = logging.getLogger(__name__)

REJECTED_STATUSES = ["low_coverage", "ambiguous_bases", "internal_stop"]
OUTLIER_MIN_SAMPLES = 4
OUTLIER_Z = 3.5
OUTLIER_MIN_RELATIVE_SCALE = 0.1


class ReportError(Exception):
    pass


def _float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def find_output_dirs(paths):
    """Expand paths to core-typer output directories (containing allele_calls.csv), one level deep."""
    found = []
    for path in paths:
        if os.path.isfile(os.path.join(path, "allele_calls.csv")):
            found.append(path)
            continue
        if os.path.isdir(path):
            children = sorted(
                os.path.join(path, name) for name in os.listdir(path)
                if os.path.isfile(os.path.join(path, name, "allele_calls.csv"))
            )
            if children:
                found.extend(children)
                continue
        raise ReportError(f"Not a core-typer output directory (no allele_calls.csv): {path}")
    return found


def _quantile(values, q):
    values = sorted(values)
    if not values:
        return None
    pos = (len(values) - 1) * q
    lo = int(pos)
    hi = min(lo + 1, len(values) - 1)
    return values[lo] + (values[hi] - values[lo]) * (pos - lo)


def load_sample(outdir):
    """Summarize one core-typer output directory for the report."""
    with open(os.path.join(outdir, "allele_calls.csv")) as f:
        calls = list(csv.DictReader(f))
    if not calls:
        raise ReportError(f"Empty allele_calls.csv in {outdir}")

    metadata = {}
    metadata_path = os.path.join(outdir, "run_metadata.json")
    if os.path.isfile(metadata_path):
        with open(metadata_path) as f:
            metadata = json.load(f)
    qc = {}
    qc_path = os.path.join(outdir, "qc.csv")
    if os.path.isfile(qc_path):
        with open(qc_path) as f:
            qc = next(csv.DictReader(f), {})

    sample_id = calls[0].get("sample_id") or metadata.get("sample_id") or os.path.basename(os.path.normpath(outdir))
    input_type = metadata.get("input_type") or ("reads" if calls[0].get("read_depth") is not None and any(c.get("read_depth") for c in calls) else "assembly")

    outcomes = {"called": 0, "novel": 0, **{s: 0 for s in REJECTED_STATUSES}, "other_rejected": 0, "no_hit": 0}
    for c in calls:
        if c["call_status"] == "called":
            outcomes["called"] += 1
        elif c["call_status"] == "no_hit":
            outcomes["no_hit"] += 1
        elif c.get("novel_allele_status") == "hashed":
            outcomes["novel"] += 1
        elif c.get("novel_allele_status") in REJECTED_STATUSES:
            outcomes[c["novel_allele_status"]] += 1
        else:
            outcomes["other_rejected"] += 1

    copy_numbers, points = [], []
    loci_with_evidence = loci_with_conflicts = 0
    for c in calls:
        cn = _float(c.get("copy_number"))
        if cn is None:
            continue
        loci_with_evidence += 1
        copy_numbers.append(round(cn, 2))
        conflicts = _float(c.get("conflict_positions")) or 0
        length = _float(c.get("template_length")) or 0
        if conflicts > 0:
            loci_with_conflicts += 1
        if conflicts > 0 or c.get("multicopy") == "True":
            points.append({
                "locus": c["locus_id"],
                "cn": round(cn, 2),
                "density": round(conflicts / length, 5) if length else 0,
                "conflicts": int(conflicts),
                "minor": _float(c.get("median_conflict_minor_fraction")) or 0,
                "span": _float(c.get("conflict_span")) or 0,
                "evidence": c.get("multicopy_evidence") or (c.get("multicopy") == "True" and "flagged") or "",
                "status": c["call_status"],
            })

    minor_hist = None
    minor_path = os.path.join(outdir, "minor_base_fractions.csv")
    if os.path.isfile(minor_path):
        with open(minor_path) as f:
            minor_hist = [[float(r["bin_start"]), float(r["bin_end"]), int(r["positions"])] for r in csv.DictReader(f)]

    hit_loci = outcomes["called"] + outcomes["novel"] + sum(outcomes[s] for s in REJECTED_STATUSES) + outcomes["other_rejected"]
    typed = outcomes["called"] + outcomes["novel"]
    mixed_fraction = None
    if minor_hist:
        total = sum(n for _, _, n in minor_hist)
        mixed = sum(n for start, _, n in minor_hist if start >= 0.1)
        mixed_fraction = mixed / total if total else None
    q1, q3 = _quantile(copy_numbers, 0.25), _quantile(copy_numbers, 0.75)
    metrics = {
        "loci_typed": typed,
        "typed_fraction": typed / hit_loci if hit_loci else None,
        "baseline_depth": _float(qc.get("baseline_read_depth")),
        "copy_number_iqr": (q3 - q1) if copy_numbers else None,
        "conflict_loci_fraction": loci_with_conflicts / loci_with_evidence if loci_with_evidence else None,
        "multicopy_loci": sum(1 for c in calls if c.get("multicopy") == "True"),
        "rejected_novel": sum(outcomes[s] for s in REJECTED_STATUSES) + outcomes["other_rejected"],
        "mixed_position_fraction": mixed_fraction,
    }
    scheme = metadata.get("scheme", {})
    return {
        "sample_id": sample_id,
        "outdir": os.path.abspath(outdir),
        "input_type": input_type,
        "core_typer_version": metadata.get("tool_versions", {}).get("core_typer"),
        "scheme": (scheme.get("locidex_config") or {}).get("db_name") or (os.path.basename(scheme["path"]) if scheme.get("path") else None),
        "num_loci": len(calls),
        "outcomes": outcomes,
        "metrics": metrics,
        "copy_numbers": copy_numbers,
        "points": points,
        "minor_hist": minor_hist,
    }


METRIC_COLUMNS = [
    # key, label, format, description
    ("loci_typed", "Loci typed", "int", "Loci called as a catalogued allele or hashed as a novel allele"),
    ("typed_fraction", "Typed / hit", "pct", "Share of loci with any hit that ended up typed (called or novel)"),
    ("baseline_depth", "Depth", "num1", "Baseline read depth: median over loci that look single-copy (reads only)"),
    ("copy_number_iqr", "Copy-number spread", "num2", "Interquartile range of copy_number; wide = uneven coverage (reads only)"),
    ("conflict_loci_fraction", "Loci w/ conflicts", "pct", "Share of loci with at least one conflicting position (reads only)"),
    ("mixed_position_fraction", "Mixed positions", "pct2", "Share of well-covered positions where the minor base is >= 10% of reads; high suggests a mixed or contaminated sample (reads only)"),
    ("multicopy_loci", "Multi-copy flags", "int", "Loci flagged as possibly multi-copy"),
    ("rejected_novel", "Rejected novel", "int", "Divergent loci whose novel allele was rejected (coverage, ambiguous bases, stops, ...)"),
]


def mark_outliers(samples):
    """
    Robust z-score per metric across the batch (median / MAD). |z| >=
    OUTLIER_Z marks a sample as an outlier for that metric. Only computed
    with >= OUTLIER_MIN_SAMPLES samples having a value.
    """
    for key, *_ in METRIC_COLUMNS:
        values = [s["metrics"][key] for s in samples if s["metrics"].get(key) is not None]
        for s in samples:
            s.setdefault("outliers", {})
        if len(values) < OUTLIER_MIN_SAMPLES:
            continue
        median = statistics.median(values)
        mad = statistics.median(abs(v - median) for v in values)
        # Floor the scale at OUTLIER_MIN_RELATIVE_SCALE of the median, so a
        # batch with very consistent values (e.g. depths 93, 94, 95) doesn't
        # mark small, unimportant differences as outliers.
        scale = max(1.4826 * mad, abs(median) * OUTLIER_MIN_RELATIVE_SCALE) or 1e-9
        for s in samples:
            v = s["metrics"].get(key)
            if v is None:
                continue
            z = (v - median) / scale
            if abs(z) >= OUTLIER_Z:
                s["outliers"][key] = "high" if z > 0 else "low"


def build_report(samples, title):
    mark_outliers(samples)
    data = {
        "title": title,
        "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "core_typer_version": __version__,
        "duplicate_depth_ratio": read_evidence.DUPLICATE_MIN_DEPTH_RATIO,
        "conflict_density_min": read_evidence.DUPLICATE_MIN_CONFLICT_DENSITY,
        "conflict_depth_min": read_evidence.DUPLICATE_CONFLICT_MIN_DEPTH_RATIO,
        "metric_columns": [{"key": k, "label": l, "format": f, "description": d} for k, l, f, d in METRIC_COLUMNS],
        "samples": samples,
    }
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    return (REPORT_TEMPLATE
            .replace("__TITLE__", html.escape(title))
            .replace("__DATA__", payload))


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="core-typer report",
        description="Write a self-contained HTML QC report for one or more core-typer output directories.",
    )
    parser.add_argument("outdirs", nargs="+", help="core-typer output directories, or folders containing them")
    parser.add_argument("-o", "--output", default="core-typer-report.html", help="Output HTML file (default: %(default)s)")
    parser.add_argument("--title", default="core-typer QC report", help="Report title")
    parser.add_argument("--log-level", default="info")
    args = parser.parse_args(argv)
    logging.basicConfig(level=args.log_level.upper(), format="%(asctime)s\t%(levelname)s:\t%(message)s")

    try:
        outdirs = find_output_dirs(args.outdirs)
        samples = [load_sample(d) for d in outdirs]
    except ReportError as e:
        logger.error(str(e))
        return 1
    ids = [s["sample_id"] for s in samples]
    duplicates = {i for i in ids if ids.count(i) > 1}
    for s in samples:
        if s["sample_id"] in duplicates:
            s["sample_id"] = f"{s['sample_id']} ({os.path.basename(s['outdir'])})"
    with open(args.output, "w") as f:
        f.write(build_report(samples, args.title))
    logger.info(f"Wrote report for {len(samples)} sample(s): {args.output}")
    return 0


REPORT_TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
.viz-root {
  color-scheme: light;
  --surface-1: #ffffff; --page: #f9f9f9;
  --text-primary: #191919; --text-secondary: #666666;
  --grid: #e7e7e7; --axis: #c2c2c2; --border: rgba(11,11,11,0.10);
  --s1: #257de0; --s2: #f47230; --s3: #00b894; --s4: #f2a600; --s5: #ee7fac; --s6: #008a17;
  --neutral: #c2c2c2; --shade: rgba(37,125,224,0.07); --shade2: rgba(244,114,48,0.08);
  --warning: #fbb315; --warning-ink: #7a5300; --row-hover: rgba(37,125,224,0.06); --selected: rgba(37,125,224,0.12);
}
@media (prefers-color-scheme: dark) {
  :root:where(:not([data-theme="light"])) .viz-root {
    color-scheme: dark;
    --surface-1: #191919; --page: #0b0b0b;
    --text-primary: #efefef; --text-secondary: #9c9c9c;
    --grid: #303030; --axis: #474747; --border: rgba(255,255,255,0.10);
    --s1: #338ced; --s2: #e76624; --s3: #00a888; --s4: #d28e05; --s5: #e24d8b; --s6: #0aac23;
    --neutral: #5a5a5a; --shade: rgba(51,140,237,0.12); --shade2: rgba(231,102,36,0.13);
    --warning: #fbb315; --warning-ink: #fbb315; --row-hover: rgba(51,140,237,0.10); --selected: rgba(51,140,237,0.20);
  }
}
:root[data-theme="dark"] .viz-root {
  color-scheme: dark;
  --surface-1: #191919; --page: #0b0b0b;
  --text-primary: #efefef; --text-secondary: #9c9c9c;
  --grid: #303030; --axis: #474747; --border: rgba(255,255,255,0.10);
  --s1: #338ced; --s2: #e76624; --s3: #00a888; --s4: #d28e05; --s5: #e24d8b; --s6: #0aac23;
  --neutral: #5a5a5a; --shade: rgba(51,140,237,0.12); --shade2: rgba(231,102,36,0.13);
  --warning: #fbb315; --warning-ink: #fbb315; --row-hover: rgba(51,140,237,0.10); --selected: rgba(51,140,237,0.20);
}
html, body { margin: 0; }
body { font-family: system-ui, -apple-system, "Segoe UI", sans-serif; }
.viz-root { background: var(--page); color: var(--text-primary); min-height: 100vh; padding: 20px 16px 48px; box-sizing: border-box; }
.wrap { max-width: 1180px; margin: 0 auto; }
h1 { font-size: 22px; margin: 0 0 4px; }
h2 { font-size: 17px; margin: 28px 0 8px; }
h3 { font-size: 14px; margin: 0 0 2px; }
.sub { color: var(--text-secondary); font-size: 13px; margin: 0 0 12px; }
.card { background: var(--surface-1); border: 1px solid var(--border); border-radius: 10px; padding: 14px 16px; }
.table-scroll { overflow-x: auto; }
table { border-collapse: collapse; width: 100%; font-size: 13px; }
th, td { padding: 6px 8px; text-align: right; border-bottom: 1px solid var(--grid); white-space: nowrap; }
th:first-child, td:first-child { text-align: left; }
th { white-space: normal; max-width: 96px; color: var(--text-secondary); font-weight: 600; cursor: pointer; user-select: none; vertical-align: bottom; }
th .arrow { font-size: 10px; }
td { font-variant-numeric: tabular-nums; }
tbody tr.sample-row { cursor: pointer; }
tbody tr.sample-row:hover { background: var(--row-hover); }
tbody tr.selected { background: var(--selected); }
/* fixed-width track after each value, bar anchored to its right edge: values line up, bar ends line up */
.celltrack { display: inline-flex; justify-content: flex-end; width: 34px; margin-left: 10px; vertical-align: middle; }
.cellbar { display: block; height: 6px; border-radius: 3px; background: var(--s1); opacity: .55; }
.flag { color: var(--warning-ink); font-weight: 600; }
.legend { display: flex; flex-wrap: wrap; gap: 6px 14px; font-size: 12px; color: var(--text-secondary); margin: 6px 0; }
.legend span::before { content: ""; display: inline-block; width: 10px; height: 10px; border-radius: 3px; background: var(--c); margin-right: 5px; vertical-align: -1px; }
.legend .dot::before { border-radius: 50%; }
.grid2 { display: grid; grid-template-columns: repeat(auto-fit, minmax(480px, 1fr)); gap: 14px; }
.chart-head { display: flex; justify-content: space-between; align-items: flex-start; gap: 8px; }
.toggle { display: inline-flex; border: 1px solid var(--border); border-radius: 6px; overflow: hidden; flex: none; }
.toggle button { font: inherit; font-size: 12px; padding: 3px 9px; border: 0; background: transparent; color: var(--text-secondary); cursor: pointer; }
.toggle button.on { background: var(--selected); color: var(--text-primary); font-weight: 600; }
.caption { font-size: 12px; color: var(--text-secondary); margin: 4px 0 0; line-height: 1.45; }
svg text { font-family: inherit; }
details { margin-top: 6px; font-size: 12px; }
details summary { cursor: pointer; color: var(--text-secondary); }
details table { font-size: 12px; margin-top: 4px; }
details .scroll { max-height: 220px; overflow: auto; }
select { font: inherit; font-size: 14px; padding: 4px 6px; border-radius: 6px; border: 1px solid var(--border); background: var(--surface-1); color: var(--text-primary); }
.meta { font-size: 13px; color: var(--text-secondary); margin: 6px 0 12px; }
.meta b { color: var(--text-primary); font-weight: 600; }
#tooltip { position: fixed; pointer-events: none; z-index: 10; background: var(--surface-1); color: var(--text-primary); border: 1px solid var(--border); border-radius: 8px; padding: 6px 9px; font-size: 12px; line-height: 1.4; box-shadow: 0 4px 14px rgba(0,0,0,.15); display: none; max-width: 260px; }
.empty { color: var(--text-secondary); font-size: 13px; padding: 30px 0; text-align: center; }
.theme-btn { float: right; font: inherit; font-size: 12px; padding: 4px 10px; border-radius: 6px; border: 1px solid var(--border); background: var(--surface-1); color: var(--text-secondary); cursor: pointer; }
</style>
</head>
<body>
<div class="viz-root">
<div class="wrap">
  <button class="theme-btn" id="theme-btn" type="button">Toggle dark mode</button>
  <h1 id="title"></h1>
  <p class="sub" id="subtitle"></p>

  <h2>Batch overview</h2>
  <p class="sub">One row per sample. Click a column to sort, click a row to open the sample below. <span class="flag">&#9888;&#9650;</span> / <span class="flag">&#9888;&#9660;</span> marks a value unusually high / low compared with the rest of the batch (robust z-score &ge; 3.5; needs &ge; 4 samples). Hover a column name for what it measures.</p>
  <div class="card table-scroll"><table id="batch"></table></div>

  <h2>Sample detail</h2>
  <label for="sample-select" class="sub">Sample: </label>
  <select id="sample-select"></select>
  <div class="meta" id="sample-meta"></div>
  <div class="grid2">
    <div class="card" id="c-outcomes"></div>
    <div class="card" id="c-copy"></div>
    <div class="card" id="c-minor"></div>
    <div class="card" id="c-conflict"></div>
  </div>
</div>
<div id="tooltip"></div>
</div>
<script id="report-data" type="application/json">__DATA__</script>
<script>
(function () {
  "use strict";
  const DATA = JSON.parse(document.getElementById("report-data").textContent);
  const SAMPLES = DATA.samples;
  const tip = document.getElementById("tooltip");
  const state = { sample: 0, sortKey: null, sortDir: -1, scales: { copy: "linear", minor: "log", conflict: "log" } };

  const esc = s => String(s).replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  const fmt = (v, f) => {
    if (v === null || v === undefined) return "\u2013";
    if (f === "int") return Math.round(v).toLocaleString();
    if (f === "pct") return (100 * v).toFixed(1) + "%";
    if (f === "pct2") return (100 * v).toFixed(2) + "%";
    if (f === "num1") return v.toFixed(1);
    if (f === "num2") return v.toFixed(2);
    return String(v);
  };
  const css = name => getComputedStyle(document.querySelector(".viz-root")).getPropertyValue(name).trim();

  function showTip(evt, htmlText) {
    tip.innerHTML = htmlText;
    tip.style.display = "block";
    const pad = 14, w = tip.offsetWidth, h = tip.offsetHeight;
    let x = evt.clientX + pad, y = evt.clientY + pad;
    if (x + w > window.innerWidth - 4) x = evt.clientX - w - pad;
    if (y + h > window.innerHeight - 4) y = evt.clientY - h - pad;
    tip.style.left = x + "px"; tip.style.top = y + "px";
  }
  function hideTip() { tip.style.display = "none"; }
  function bindTips(root) {
    root.querySelectorAll("[data-tip]").forEach(el => {
      el.addEventListener("mousemove", e => showTip(e, el.getAttribute("data-tip")));
      el.addEventListener("mouseleave", hideTip);
    });
  }

  /* ---------- header ---------- */
  document.getElementById("title").textContent = DATA.title;
  const schemes = [...new Set(SAMPLES.map(s => s.scheme).filter(Boolean))];
  document.getElementById("subtitle").textContent =
    `${SAMPLES.length} sample${SAMPLES.length === 1 ? "" : "s"} \u00b7 scheme: ${schemes.join(", ") || "unknown"} \u00b7 generated ${DATA.generated} by core-typer ${DATA.core_typer_version}`;
  document.getElementById("theme-btn").addEventListener("click", () => {
    const root = document.documentElement;
    const dark = root.getAttribute("data-theme") === "dark" ||
      (!root.getAttribute("data-theme") && matchMedia("(prefers-color-scheme: dark)").matches);
    root.setAttribute("data-theme", dark ? "light" : "dark");
    renderSample();
  });

  /* ---------- batch table ---------- */
  const COLS = DATA.metric_columns;
  function renderBatch() {
    const order = SAMPLES.map((s, i) => i);
    if (state.sortKey) {
      order.sort((a, b) => {
        const va = state.sortKey === "sample_id" ? SAMPLES[a].sample_id : SAMPLES[a].metrics[state.sortKey];
        const vb = state.sortKey === "sample_id" ? SAMPLES[b].sample_id : SAMPLES[b].metrics[state.sortKey];
        if (va === null || va === undefined) return 1;
        if (vb === null || vb === undefined) return -1;
        return (va < vb ? -1 : va > vb ? 1 : 0) * state.sortDir;
      });
    } else {
      const nOut = s => Object.keys(s.outliers || {}).length;
      order.sort((a, b) => nOut(SAMPLES[b]) - nOut(SAMPLES[a]) || SAMPLES[a].sample_id.localeCompare(SAMPLES[b].sample_id));
    }
    const maxes = {};
    COLS.forEach(c => { maxes[c.key] = Math.max(0, ...SAMPLES.map(s => s.metrics[c.key] || 0)); });
    const arrow = k => state.sortKey === k ? `<span class="arrow">${state.sortDir > 0 ? "\u25b2" : "\u25bc"}</span>` : "";
    let h = `<thead><tr><th data-key="sample_id" title="Sample id">Sample ${arrow("sample_id")}</th><th title="Input type">Input</th>`;
    COLS.forEach(c => { h += `<th data-key="${c.key}" title="${esc(c.description)}">${esc(c.label)} ${arrow(c.key)}</th>`; });
    h += "</tr></thead><tbody>";
    order.forEach(i => {
      const s = SAMPLES[i];
      h += `<tr class="sample-row${i === state.sample ? " selected" : ""}" data-i="${i}"><td>${esc(s.sample_id)}</td><td>${esc(s.input_type)}</td>`;
      COLS.forEach(c => {
        const v = s.metrics[c.key];
        const out = (s.outliers || {})[c.key];
        const bw = v !== null && v !== undefined && maxes[c.key] > 0 ? Math.max(1, Math.round(28 * v / maxes[c.key])) : 0;
        h += `<td>${out ? `<span class="flag" title="Outlier: ${out} for this batch">\u26a0${out === "high" ? "\u25b2" : "\u25bc"} </span>` : ""}${fmt(v, c.format)}` +
             `<span class="celltrack">${bw ? `<span class="cellbar" style="width:${bw}px"></span>` : ""}</span></td>`;
      });
      h += "</tr>";
    });
    h += "</tbody>";
    const table = document.getElementById("batch");
    table.innerHTML = h;
    table.querySelectorAll("th[data-key]").forEach(th => th.addEventListener("click", () => {
      const k = th.getAttribute("data-key");
      if (state.sortKey === k) state.sortDir = -state.sortDir; else { state.sortKey = k; state.sortDir = k === "sample_id" ? 1 : -1; }
      renderBatch();
    }));
    table.querySelectorAll("tr.sample-row").forEach(tr => tr.addEventListener("click", () => {
      state.sample = +tr.getAttribute("data-i");
      document.getElementById("sample-select").value = state.sample;
      toHash();
      renderBatch(); renderSample();
      document.getElementById("sample-select").scrollIntoView({ behavior: "smooth", block: "start" });
    }));
  }

  /* ---------- chart helpers ---------- */
  const W = 520, H = 260, M = { l: 54, r: 14, t: 12, b: 40 };
  const PW = W - M.l - M.r, PH = H - M.t - M.b;
  function linScale(d0, d1, r0, r1) { return v => r0 + (v - d0) / (d1 - d0 || 1) * (r1 - r0); }
  function logScale(d0, d1, r0, r1) { const a = Math.log10(d0), b = Math.log10(d1); return v => r0 + (Math.log10(v) - a) / (b - a || 1) * (r1 - r0); }
  function niceTicks(max, n) {
    if (max <= 0) return [0];
    const raw = max / n, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => s >= raw);
    const t = []; for (let v = 0; v <= max + 1e-9; v += step) t.push(+v.toFixed(10)); return t;
  }
  function logTicks(d0, d1) { const t = []; for (let p = Math.floor(Math.log10(d0)); p <= Math.ceil(Math.log10(d1)); p++) { const v = Math.pow(10, p); if (v >= d0 * 0.999 && v <= d1 * 1.001) t.push(v); } return t; }
  const tickLabel = v => v >= 1e6 ? (v / 1e6) + "M" : v >= 1e3 ? (v / 1e3) + "k" : String(+v.toPrecision(3));
  function axes(xTicks, xs, xLab, yTicks, ys, yLab, xFmt) {
    let g = "";
    yTicks.forEach(v => { const y = ys(v); g += `<line x1="${M.l}" x2="${W - M.r}" y1="${y}" y2="${y}" stroke="var(--grid)" stroke-width="1"/>` +
      `<text x="${M.l - 6}" y="${y + 4}" text-anchor="end" font-size="11" fill="var(--text-secondary)">${tickLabel(v)}</text>`; });
    g += `<line x1="${M.l}" x2="${W - M.r}" y1="${M.t + PH}" y2="${M.t + PH}" stroke="var(--axis)" stroke-width="1"/>`;
    xTicks.forEach(v => { const x = xs(v); g += `<line x1="${x}" x2="${x}" y1="${M.t + PH}" y2="${M.t + PH + 4}" stroke="var(--axis)"/>` +
      `<text x="${x}" y="${M.t + PH + 16}" text-anchor="middle" font-size="11" fill="var(--text-secondary)">${xFmt ? xFmt(v) : tickLabel(v)}</text>`; });
    g += `<text x="${M.l + PW / 2}" y="${H - 4}" text-anchor="middle" font-size="11" fill="var(--text-secondary)">${esc(xLab)}</text>`;
    g += `<text transform="translate(12,${M.t + PH / 2}) rotate(-90)" text-anchor="middle" font-size="11" fill="var(--text-secondary)">${esc(yLab)}</text>`;
    return g;
  }
  function svgWrap(inner, label) { return `<svg viewBox="0 0 ${W} ${H}" width="100%" role="img" aria-label="${esc(label)}">${inner}</svg>`; }
  function toggleHtml(key) {
    const s = state.scales[key];
    return `<div class="toggle" role="group" aria-label="Axis scale"><button type="button" data-scale="${key}:linear" class="${s === "linear" ? "on" : ""}">Linear</button><button type="button" data-scale="${key}:log" class="${s === "log" ? "on" : ""}">Log</button></div>`;
  }
  function bindToggles(el) {
    el.querySelectorAll("[data-scale]").forEach(b => b.addEventListener("click", () => {
      const [k, v] = b.getAttribute("data-scale").split(":"); state.scales[k] = v; renderSample();
    }));
  }
  function tableHtml(headers, rows) {
    return `<details><summary>Show data table</summary><div class="scroll"><table><thead><tr>${headers.map(h => `<th>${esc(h)}</th>`).join("")}</tr></thead><tbody>` +
      rows.map(r => `<tr>${r.map(c => `<td>${esc(c)}</td>`).join("")}</tr>`).join("") + `</tbody></table></div></details>`;
  }
  function histogram(bins, scale, opts) {
    // bins: [{x0, x1, n, tip}]
    const maxN = Math.max(1, ...bins.map(b => b.n));
    const isLog = scale === "log";
    const ys = isLog ? logScale(0.8, maxN * 1.5, M.t + PH, M.t) : linScale(0, maxN * 1.05, M.t + PH, M.t);
    const xs = linScale(opts.x0, opts.x1, M.l, M.l + PW);
    const yTicks = isLog ? logTicks(1, maxN * 1.5) : niceTicks(maxN * 1.05, 4);
    let g = axes(opts.xTicks, xs, opts.xLabel, yTicks, ys, isLog ? "Count (log)" : "Count", opts.xFmt);
    (opts.shades || []).forEach(sh => { g += `<rect x="${xs(sh.from)}" y="${M.t}" width="${xs(Math.min(sh.to, opts.x1)) - xs(sh.from)}" height="${PH}" fill="${sh.fill}"/>`; });
    bins.forEach(b => {
      const x = xs(b.x0) + 1, w = Math.max(1, xs(b.x1) - xs(b.x0) - 2);
      if (b.n > 0) {
        const y = isLog ? ys(Math.max(b.n, 1)) : ys(b.n), h = M.t + PH - y;
        const r = Math.min(4, w / 2, h);
        g += `<path d="M${x},${M.t + PH} V${y + r} Q${x},${y} ${x + r},${y} H${x + w - r} Q${x + w},${y} ${x + w},${y + r} V${M.t + PH} Z" fill="var(--s1)"/>`;
      }
      g += `<rect x="${xs(b.x0)}" y="${M.t}" width="${Math.max(1, xs(b.x1) - xs(b.x0))}" height="${PH}" fill="transparent" data-tip="${esc(b.tip)}"/>`;
    });
    (opts.lines || []).forEach(l => {
      const x = xs(l.x);
      g += `<line x1="${x}" x2="${x}" y1="${M.t}" y2="${M.t + PH}" stroke="var(--text-secondary)" stroke-width="1.5" stroke-dasharray="${l.dash || "4 3"}"/>` +
           `<text x="${x + 4}" y="${M.t + 12}" font-size="11" fill="var(--text-secondary)">${esc(l.label)}</text>`;
    });
    return svgWrap(g, opts.label);
  }

  /* ---------- sample charts ---------- */
  const OUTCOMES = [
    ["called", "Called (catalogued)", "--s1"],
    ["novel", "Novel allele hashed", "--s2"],
    ["low_coverage", "Rejected: low coverage", "--s3"],
    ["ambiguous_bases", "Rejected: ambiguous bases", "--s4"],
    ["internal_stop", "Rejected: internal stop", "--s5"],
    ["other_rejected", "Rejected: other", "--s6"],
    ["no_hit", "No hit (absent)", "--neutral"],
  ];
  function chartOutcomes(s) {
    const el = document.getElementById("c-outcomes");
    const total = s.num_loci || 1;
    const hit = total - s.outcomes.no_hit;
    let x = M.l, g = "";
    const barY = 50, barH = 34, bw = PW;
    const segs = OUTCOMES.map(([k, label, c]) => ({ k, label, c, n: s.outcomes[k] || 0 })).filter(o => o.n > 0);
    segs.forEach((o, i) => {
      const w = bw * o.n / total;
      const gap = i < segs.length - 1 ? 2 : 0;
      const pct = (100 * o.n / total).toFixed(1);
      g += `<rect x="${x}" y="${barY}" width="${Math.max(0.5, w - gap)}" height="${barH}" rx="${w > 8 ? 4 : 0}" fill="var(${o.c})" data-tip="<b>${esc(o.label)}</b><br>${o.n.toLocaleString()} loci (${pct}% of scheme${o.k !== "no_hit" ? `, ${(100 * o.n / (hit || 1)).toFixed(1)}% of hit loci` : ""})"/>`;
      x += w;
    });
    // second bar: hit loci only (excludes absent), so the typed/rejected split is readable for wgMLST schemes
    let x2 = M.l; const bar2Y = 130;
    const hitSegs = segs.filter(o => o.k !== "no_hit");
    hitSegs.forEach((o, i) => {
      const w = bw * o.n / (hit || 1);
      const gap = i < hitSegs.length - 1 ? 2 : 0;
      g += `<rect x="${x2}" y="${bar2Y}" width="${Math.max(0.5, w - gap)}" height="${barH}" rx="${w > 8 ? 4 : 0}" fill="var(${o.c})" data-tip="<b>${esc(o.label)}</b><br>${o.n.toLocaleString()} of ${hit.toLocaleString()} hit loci (${(100 * o.n / (hit || 1)).toFixed(1)}%)"/>`;
      if (w > 46) g += `<text x="${x2 + 6}" y="${bar2Y + barH / 2 + 4}" font-size="11" fill="${o.k === "ambiguous_bases" ? "#0b0b0b" : "#ffffff"}">${(100 * o.n / hit).toFixed(0)}%</text>`;
      x2 += w;
    });
    g += `<text x="${M.l}" y="${barY - 8}" font-size="12" fill="var(--text-secondary)">All ${total.toLocaleString()} scheme loci</text>`;
    g += `<text x="${M.l}" y="${bar2Y - 8}" font-size="12" fill="var(--text-secondary)">The ${hit.toLocaleString()} loci with a hit</text>`;
    const legend = `<div class="legend">${segs.map(o => `<span style="--c:var(${o.c})">${esc(o.label)}</span>`).join("")}</div>`;
    el.innerHTML = `<div class="chart-head"><div><h3>Locus outcomes</h3></div></div>${legend}` +
      `<svg viewBox="0 0 ${W} 190" width="100%" role="img" aria-label="Locus outcomes">${g}</svg>` +
      `<p class="caption">Typed = called + novel. A high share of rejected novel alleles, compared with the rest of the batch, points to low or uneven coverage, contamination, or a divergent strain. wgMLST schemes have many absent (accessory) loci, so the lower bar shows only loci with a hit.</p>` +
      tableHtml(["Outcome", "Loci", "% of scheme", "% of hit loci"], OUTCOMES.map(([k, label]) => [label, s.outcomes[k] || 0, (100 * (s.outcomes[k] || 0) / total).toFixed(1), k === "no_hit" ? "" : (100 * (s.outcomes[k] || 0) / (hit || 1)).toFixed(1)]));
    bindTips(el);
  }

  function chartCopy(s) {
    const el = document.getElementById("c-copy");
    const head = `<div class="chart-head"><div><h3>Copy-number distribution</h3><p class="caption">Per-locus read depth relative to the genome-wide baseline.</p></div>${toggleHtml("copy")}</div>`;
    if (!s.copy_numbers.length) { el.innerHTML = head + `<div class="empty">No read evidence (assembly/CDS input, or no loci found).</div>`; return; }
    const step = 0.05, maxX = 4;
    const nb = Math.round(maxX / step), counts = new Array(nb + 1).fill(0);
    s.copy_numbers.forEach(v => { counts[Math.min(nb, Math.floor(v / step))]++; });
    const bins = counts.map((n, i) => {
      const x0 = i * step, x1 = i === nb ? maxX + step * 2 : (i + 1) * step;
      const lab = i === nb ? `\u2265 ${maxX}` : `${x0.toFixed(2)}\u2013${(x0 + step).toFixed(2)}`;
      return { x0, x1, n, tip: `<b>copy number ${lab}</b><br>${n.toLocaleString()} loci` };
    });
    const r = DATA.duplicate_depth_ratio;
    const over = s.copy_numbers.filter(v => v >= r).length;
    el.innerHTML = head + histogram(bins, state.scales.copy, {
      x0: 0, x1: maxX + step * 2, xTicks: [0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4], xFmt: v => v === 4 ? "\u22654" : String(v),
      xLabel: "copy_number", label: "Copy-number histogram",
      lines: [{ x: 1, label: "1 copy", dash: "2 3" }, { x: r, label: `flag \u2265 ${r}` }],
      shades: [{ from: r, to: maxX + step * 2, fill: "var(--shade)" }],
    }) + `<p class="caption">A good sample has one tight peak at 1.0. A wide or skewed peak means uneven coverage (GC bias, or higher coverage near the replication origin), which makes depth-based flags less reliable. Loci in the shaded area are flagged (${over.toLocaleString()} here); a cluster near 2 or 3 suggests duplicates or a plasmid. Use Log to see small groups next to the main peak.</p>` +
      tableHtml(["copy_number bin", "Loci"], bins.filter(b => b.n > 0).map((b, i) => [b.x0 >= maxX ? `\u2265 ${maxX}` : `${b.x0.toFixed(2)}\u2013${(b.x0 + step).toFixed(2)}`, b.n]));
    bindToggles(el); bindTips(el);
  }

  function chartMinor(s) {
    const el = document.getElementById("c-minor");
    const head = `<div class="chart-head"><div><h3>Minor-base fraction (contamination check)</h3><p class="caption">All well-covered positions (\u2265 10 reads), genome-wide.</p></div>${toggleHtml("minor")}</div>`;
    if (!s.minor_hist) { el.innerHTML = head + `<div class="empty">Not available: needs read input from core-typer with minor_base_fractions.csv.</div>`; return; }
    const total = s.minor_hist.reduce((a, b) => a + b[2], 0) || 1;
    const bins = s.minor_hist.map(([x0, x1, n]) => ({ x0, x1, n, tip: `<b>minor fraction ${x0.toFixed(2)}\u2013${x1.toFixed(2)}</b><br>${n.toLocaleString()} positions (${(100 * n / total).toPrecision(2)}%)` }));
    const mixed = s.metrics.mixed_position_fraction;
    el.innerHTML = head + histogram(bins, state.scales.minor, {
      x0: 0, x1: 0.5, xTicks: [0, 0.1, 0.2, 0.3, 0.4, 0.5], xFmt: v => v.toFixed(1),
      xLabel: "share of reads with the second most common base", label: "Minor-base fraction histogram",
      lines: [{ x: 0.1, label: "10%" }],
    }) + `<p class="caption">A pure isolate puts nearly all positions in the lowest bins (sequencing error) and tails off smoothly. A second strain mixed in at fraction <i>f</i> adds a separate bump near <i>f</i> spread across many positions; duplicated loci add a few positions near 0.5. ${fmt(mixed, "pct2")} of positions here are at \u2265 10%. Log is the default because the error peak dwarfs everything else.</p>` +
      tableHtml(["Minor fraction bin", "Positions"], s.minor_hist.map(([a, b, n]) => [`${a.toFixed(2)}\u2013${b.toFixed(2)}`, n]));
    bindToggles(el); bindTips(el);
  }

  const EVID = [
    ["", "Not flagged", "--neutral"],
    ["depth", "Flagged: depth", "--s1"],
    ["mixed_bases", "Flagged: mixed bases", "--s2"],
    ["depth+mixed_bases", "Flagged: both", "--s3"],
  ];
  function chartConflict(s) {
    const el = document.getElementById("c-conflict");
    const head = `<div class="chart-head"><div><h3>Conflict map</h3><p class="caption">Loci with conflicting positions or a multi-copy flag.</p></div>${toggleHtml("conflict")}</div>`;
    const pts = s.points.filter(p => p.cn !== null);
    if (!s.copy_numbers.length) { el.innerHTML = head + `<div class="empty">No read evidence (assembly/CDS input).</div>`; return; }
    const isLog = state.scales.conflict === "log";
    const maxX = Math.max(4, ...pts.map(p => p.cn)) * 1.05;
    const minX = isLog ? 0.1 : 0;
    const xs = isLog ? logScale(minX, maxX, M.l, M.l + PW) : linScale(0, maxX, M.l, M.l + PW);
    // y: conflict density (per bp), log; loci with none sit on a "0" band at the bottom
    const dens = pts.map(p => p.density).filter(d => d > 0);
    const yMin = 0.0005, yMax = Math.max(0.05, ...dens) * 1.3;
    const yPlot = logScale(yMin, yMax, M.t + PH - 18, M.t);
    const ys = d => d > 0 ? yPlot(Math.max(d, yMin)) : M.t + PH - 6;
    const xTicks = isLog ? [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50].filter(v => v <= maxX) : niceTicks(maxX, 6);
    const yTicks = logTicks(yMin, yMax);
    let g = "";
    // shaded flag regions
    const r = DATA.duplicate_depth_ratio, dmin = DATA.conflict_density_min, cmin = DATA.conflict_depth_min;
    g += `<rect x="${xs(Math.max(r, minX))}" y="${M.t}" width="${M.l + PW - xs(Math.max(r, minX))}" height="${PH}" fill="var(--shade)"/>`;
    g += `<rect x="${xs(Math.max(cmin, minX))}" y="${M.t}" width="${M.l + PW - xs(Math.max(cmin, minX))}" height="${yPlot(dmin) - M.t}" fill="var(--shade2)"/>`;
    yTicks.forEach(v => { const y = yPlot(v); g += `<line x1="${M.l}" x2="${W - M.r}" y1="${y}" y2="${y}" stroke="var(--grid)"/><text x="${M.l - 6}" y="${y + 4}" text-anchor="end" font-size="11" fill="var(--text-secondary)">${tickLabel(v)}</text>`; });
    g += `<text x="${M.l - 6}" y="${M.t + PH - 2}" text-anchor="end" font-size="11" fill="var(--text-secondary)">0</text>`;
    g += `<line x1="${M.l}" x2="${W - M.r}" y1="${M.t + PH}" y2="${M.t + PH}" stroke="var(--axis)"/>`;
    xTicks.forEach(v => { const x = xs(v); g += `<line x1="${x}" x2="${x}" y1="${M.t + PH}" y2="${M.t + PH + 4}" stroke="var(--axis)"/><text x="${x}" y="${M.t + PH + 16}" text-anchor="middle" font-size="11" fill="var(--text-secondary)">${tickLabel(v)}</text>`; });
    g += `<text x="${M.l + PW / 2}" y="${H - 4}" text-anchor="middle" font-size="11" fill="var(--text-secondary)">copy_number${isLog ? " (log)" : ""}</text>`;
    g += `<text transform="translate(12,${M.t + PH / 2}) rotate(-90)" text-anchor="middle" font-size="11" fill="var(--text-secondary)">conflicts per bp (log)</text>`;
    g += `<text x="${xs(Math.max(r, minX)) + 4}" y="${M.t + PH - 22}" font-size="10" fill="var(--text-secondary)">depth flag</text>`;
    g += `<text x="${M.l + PW - 4}" y="${M.t + 12}" text-anchor="end" font-size="10" fill="var(--text-secondary)">mixed-bases region</text>`;
    const order = ["", "mixed_bases", "depth", "depth+mixed_bases"];
    const sorted = pts.slice().sort((a, b) => order.indexOf(a.evidence) - order.indexOf(b.evidence));
    sorted.forEach(p => {
      const e = EVID.find(x => x[0] === p.evidence) || EVID[0];
      const x = xs(Math.max(Math.min(p.cn, maxX), minX)), y = ys(p.density);
      g += `<circle cx="${x}" cy="${y}" r="4" fill="var(${e[2]})" stroke="var(--surface-1)" stroke-width="1.5" data-tip="<b>${esc(p.locus)}</b> (${esc(p.status)})<br>copy number ${p.cn}<br>${p.conflicts} conflicts (${(1000 * p.density).toFixed(1)}/kb), median minor ${p.minor}<br>span ${p.span}${p.evidence ? `<br>flag: ${esc(p.evidence)}` : ""}"/>`;
    });
    const nFlag = pts.filter(p => p.evidence).length;
    const legend = `<div class="legend">${EVID.map(e => `<span class="dot" style="--c:var(${e[2]})">${esc(e[1])}</span>`).join("")}</div>`;
    el.innerHTML = head + legend + svgWrap(g, "Conflict map") +
      `<p class="caption">${pts.length.toLocaleString()} loci shown, ${nFlag.toLocaleString()} flagged; loci with no conflicts and no flag are omitted. Diverged duplicates sit top-right of the mixed-bases region; identical duplicates sit on the 0 band at copy number \u2265 ${r}. A mixed or contaminated sample shows a broad cloud of conflicted loci at normal depth. The mixed-bases flag also needs the conflicts to be balanced (median minor \u2265 0.3) and spread across the locus, so not every point in the orange region is flagged.</p>` +
      tableHtml(["Locus", "Status", "copy_number", "Conflicts", "Per kb", "Median minor", "Span", "Flag"],
        pts.slice().sort((a, b) => b.density - a.density).map(p => [p.locus, p.status, p.cn, p.conflicts, (1000 * p.density).toFixed(1), p.minor, p.span, p.evidence || ""]));
    bindToggles(el); bindTips(el);
  }

  function renderSample() {
    const s = SAMPLES[state.sample];
    if (!s) return;
    const m = s.metrics;
    document.getElementById("sample-meta").innerHTML =
      `<b>${esc(s.sample_id)}</b> \u00b7 ${esc(s.input_type)} \u00b7 ${s.num_loci.toLocaleString()} scheme loci \u00b7 ${fmt(m.loci_typed, "int")} typed` +
      (m.baseline_depth ? ` \u00b7 baseline depth ${fmt(m.baseline_depth, "num1")}\u00d7` : "") +
      ` \u00b7 <span title="${esc(s.outdir)}">${esc(s.outdir)}</span>`;
    chartOutcomes(s); chartCopy(s); chartMinor(s); chartConflict(s);
  }

  const sel = document.getElementById("sample-select");
  sel.innerHTML = SAMPLES.map((s, i) => `<option value="${i}">${esc(s.sample_id)}</option>`).join("");
  // #sample=<id> in the URL selects a sample, so a view can be linked to
  const fromHash = () => {
    const m = location.hash.match(/^#sample=(.*)$/);
    const i = m ? SAMPLES.findIndex(s => s.sample_id === decodeURIComponent(m[1])) : -1;
    if (i >= 0) { state.sample = i; sel.value = i; }
  };
  const toHash = () => history.replaceState(null, "", "#sample=" + encodeURIComponent(SAMPLES[state.sample].sample_id));
  sel.addEventListener("change", () => { state.sample = +sel.value; toHash(); renderBatch(); renderSample(); });
  window.addEventListener("hashchange", () => { fromHash(); renderBatch(); renderSample(); });
  fromHash();
  renderBatch(); renderSample();
})();
</script>
</body>
</html>
"""

if __name__ == "__main__":
    sys.exit(main())
