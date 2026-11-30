"""
report.py

Outputs of diuQC: ``qc_features.tsv``, ``qc_samples.tsv``, the static
report ``qc_report.md`` with its figures in ``qc_plots/`` and the
interactive ``qc_report.html`` (plotly, with plotly.js embedded so it
opens without a connection). Both reports share one structure: the
findings in plain language first, then the checks with fixed cuts,
where the dataset lies among the reference null partitions, one
section per module with a figure and a compact table (one row per
metric, one column per condition), and an appendix with the
recalculation without outlier samples and the full table. The HTML
report opens with one tile per module (status, a headline number and
the findings of the module); every section has a question-mark button
that opens, inside the same file, the chapter of the reading guide with
the simulated examples of that module (the guide is also written as
``qc_guide.html``). There is no global verdict.

Version: 0.4
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import html
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from diuqc import __version__
from diuqc.findings import (
    EXTREME_PERCENTILE,
    LEVELS,
    Finding,
    all_findings,
    format_percentile,
    format_value,
    main_rows,
)
from diuqc.flags import FLAG_ORDER, load_references
from diuqc.glossary import MODULE_TITLES, describe, scope_label
from diuqc.guide import guide_panels, write_guide
from diuqc.io import write_text
from diuqc.pipeline import QcResult
from diuqc.plots import all_figures, condition_colours, scope_colour
from diuqc.theme import (
    GUIDE_FILE,
    PANEL_PREFIX,
    STATUS,
    TOOL_NAME,
    help_link,
    page,
    percentile_track,
    section_head,
    status_chip,
)

# Module sections: module, figure key (or None) and how to read them.
SECTIONS = (
    ("design", ("design",),
     "Left: library size of every sample per condition (|r| near 0: "
     "balanced). Right: how the samples of each condition spread over "
     "the levels of every recorded covariate (Cramér's V near 0: "
     "balanced; near 1: the covariate is the condition). These are the "
     "checks with fixed cuts."),
    ("depth", ("saturation",),
     "Testable units when the reads are subsampled, as a percentage of "
     "the units with all the reads: the DRIMSeq filter (black, used by "
     "DIU workflows) and isoforms of mean count >= 1 (grey). A curve "
     "that still rises at 100 % means more reads would add units; "
     "almost every dataset does. The grey bar at 75 % is the range of "
     "the reference partitions of the same technology (5-95 %) and the "
     "tick their typical value: a DRIMSeq point below the bar is "
     "unusually far from saturation."),
    ("variance", ("rho_depth", "rho_ratio"),
     "rho is the overdispersion of the usage of an isoform between "
     "replicates (0 = only the sampling noise of the reads). Top: each "
     "point is a unit; the black line is the trend of rho with depth "
     "and the coloured points are units well above it (the interactive "
     "figure draws a random sample of the units). The title compares "
     "their share with the share typical of the reference partitions "
     "and the share that only 5 % of them exceed. Bottom: distribution "
     "of rho per condition; a curve shifted to the right is a condition "
     "whose replicates disagree more."),
    ("structure", ("structure",),
     "Principal components of the residuals within each condition. On "
     "the right, the share of variance of every component against the "
     "95 % quantile after permuting the samples. A first component a "
     "little above the dashed line is normal; the marks at component 1 "
     "and the title give how strong it is in a typical reference "
     "partition and in the 95th percentile of them."),
    ("outliers", ("samples",),
     "Left: residuals of every sample (a wide or shifted box is a "
     "sample that behaves differently). Right: residual variance "
     "against library size; samples above the dashed fence are "
     "flagged."),
    ("genetic", ("genetic",),
     "Units whose replicates split into two separated clusters of "
     "usage, as a segregating splicing QTL would produce. Each row is "
     "one of the deepest such units and each point a replicate; a few "
     "units split by chance in every dataset."),
    ("quantifier", ("ties",),
     "Signature of the quantifier. Left: counts of the two isoforms of "
     "tied pairs in every sample; points on the dashed diagonal are "
     "exact ties. Right: share of genes with a tied pair against the "
     "share expected by chance (pairs of isoforms of different genes). "
     "Fractional counts and isoform classes are in the table."),
    ("calibration", ("null_splits",),
     "Each condition is split in two at random many times and tested "
     "with the binomial model of diuQC. Without extra variance the "
     "p-values are flat at density 1 (dashed line). The binomial model "
     "ignores the biological variation between replicates, so almost "
     "every real dataset shows a peak near 0: the black marks on the "
     "first bar give the height typical of the reference partitions "
     "and the height that only 5 % of them exceed."),
    ("density", ("density",),
     "The only module that looks at the difference between the "
     "conditions. Left: z-scores of every gene with the theoretical "
     "null N(0, 1) (dashed) and the empirical null fitted on the centre "
     "(solid). Right: width of the empirical null per depth stratum; a "
     "stratum above the red line with few null genes (pi0 < 0.7) "
     "raises the dense-signal warning."),
)
# Caption of the percentile figure.
PERCENTILE_TEXT = (
    "Percentile of every metric without a fixed cut among the reference "
    "null partitions of the same technology (one point per condition, "
    "black for the whole dataset or the contrast). The shaded ends hold "
    "the 5 % most extreme partitions. A percentile describes where the "
    "dataset lies; it is not a validated threshold (see the README, "
    "section Cuts).")
# Resolution of the static figures.
DPI = 150
# Headline metric of every module, shown on its tile.
HEADLINES = {"design": "replicates_min", "depth": "universe_mean1",
             "variance": "rho_q50_d1", "structure": "n_pcs",
             "outliers": "n_outlier_samples", "genetic": "bimodal_share",
             "quantifier": "tie_genes", "calibration": "null_excess",
             "density": "sigma_max"}
# Largest number of metrics of a module shown in its table; past it,
# only the key metrics are shown and the others are folded below.
MAX_TABLE_ROWS = 6
# Key metrics of the modules with more than MAX_TABLE_ROWS metrics.
KEY_METRICS = {
    "depth": ("universe_mean1", "universe_dm", "saturation_75",
              "depth_q50", "depth_limited_share"),
    "variance": ("rho_q50_d1", "rho_q90_d1", "rho_tail_d1", "rho_ratio",
                 "disp_outlier_share"),
}
# Line of a tile without findings, by status.
QUIET_LINES = {"green": "Within the usual range of the references.",
               "grey": "Not computed for this dataset."}


def scope_columns(rows: pd.DataFrame, conditions: list[str]) -> list[str]:
    """Scopes present in some rows, in the order of the tables.

    Args:
        rows: Metric rows.
        conditions: Conditions of the dataset.

    Returns:
        ``dataset``, ``contrast`` and ``group:<condition>`` that occur.
    """
    order = ["dataset", "contrast"] + [f"group:{c}" for c in conditions]
    result = [s for s in order if s in set(rows["scope"])]

    return result


def column_label(scope: str, contrast: tuple[str, str] | None) -> str:
    """Header of the column of a scope.

    Args:
        scope: Scope.
        contrast: Conditions compared, or None.

    Returns:
        Readable header.
    """
    if scope == "contrast" and contrast is not None:
        label = f"{contrast[0]} vs {contrast[1]}"
    else:
        label = scope_label(scope)
    result = label

    return result


def is_extreme(percentile: float) -> bool:
    """Whether a percentile lies in the shaded ends.

    Args:
        percentile: Percentile or NaN.

    Returns:
        True when it is at most 5 or at least 95.
    """
    result = bool(pd.notna(percentile)
                  and (percentile <= EXTREME_PERCENTILE
                       or percentile >= 100 - EXTREME_PERCENTILE))

    return result


def split_rows(rows: pd.DataFrame, module: str
               ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Rows shown in the table of a module and rows folded below it.

    Args:
        rows: Metric rows of the module (no recalculation).
        module: Module.

    Returns:
        Rows of the key metrics (all of them when the module has at
        most ``MAX_TABLE_ROWS`` metrics) and the other rows.
    """
    metrics = list(dict.fromkeys(rows["metric"]))
    keys = (KEY_METRICS.get(module, metrics)
            if len(metrics) > MAX_TABLE_ROWS else metrics)
    shown = rows["metric"].isin(keys)
    result = (rows[shown], rows[~shown])

    return result


def folded_note(folded: pd.DataFrame,
                contrast: tuple[str, str] | None) -> str:
    """Sentence on the folded metrics that lie in the shaded ends.

    Args:
        folded: Rows folded below the table.
        contrast: Conditions compared, or None.

    Returns:
        The sentence, or an empty string when none is extreme.
    """
    parts = []
    for metric in dict.fromkeys(folded["metric"]):
        cells = folded[(folded["metric"] == metric)
                       & folded["ref_percentile"].map(is_extreme)]
        if not cells.empty:
            where = ", ".join(
                f"{column_label(r['scope'], contrast)} p"
                f"{format_percentile(r['ref_percentile'])}"
                for _, r in cells.iterrows())
            parts.append(f"{describe(metric).name} ({where})")
    result = ("Also in the 5 % most extreme among the other metrics: "
              + "; ".join(parts) + "." if parts else "")

    return result


def cut_text(row: pd.Series) -> str:
    """Text of the fixed cuts of a metric.

    Args:
        row: Flagged metric row with a direction.

    Returns:
        For example ``green <= 0.3, red > 0.7``.
    """
    green, amber = format_value(row["green_cut"]), format_value(
        row["amber_cut"])
    if row["direction"] == "low":
        text = f"green >= {green}, red < {amber}"
    else:
        text = f"green <= {green}, red > {amber}"
    result = text

    return result


def flag_chip(flag: str) -> str:
    """HTML chip of the flag of a metric with a fixed cut.

    Args:
        flag: ``green``, ``amber``, ``red`` or ``unusual``.

    Returns:
        The chip, labelled with the flag itself.
    """
    result = status_chip(flag, flag)

    return result


def module_status(rows: pd.DataFrame, findings: list[Finding],
                  module: str) -> str:
    """Status of a module for its tile and its section.

    Args:
        rows: Metric rows of the full samples.
        findings: Findings of the report.
        module: Module.

    Returns:
        ``red`` or ``amber`` when a cut of the module is crossed,
        ``unusual`` when a finding of the module comes from the
        reference partitions, ``grey`` when nothing was computed and
        ``green`` otherwise.
    """
    flags = set(rows.loc[rows["module"] == module, "flag"])
    levels = {f.level for f in findings if f.module == module}
    if "red" in flags:
        status = "red"
    elif "amber" in flags:
        status = "amber"
    elif "unusual" in levels:
        status = "unusual"
    elif not flags - {"grey"}:
        status = "grey"
    else:
        status = "green"
    result = status

    return result


def headline(rows: pd.DataFrame, module: str,
             contrast: tuple[str, str] | None) -> tuple[str, str]:
    """Headline number of a module.

    Args:
        rows: Metric rows of the full samples.
        module: Module.
        contrast: Conditions compared, or None.

    Returns:
        (readable name, values), with one value per scope separated by
        middle dots; empty strings when the metric is missing.
    """
    part = rows[(rows["metric"] == HEADLINES.get(module, ""))
                & (rows["flag"] != "grey")]
    if part.empty:
        output = ("", "")
    else:
        values = [format_value(r["value"]) if len(part) == 1 else
                  f"{column_label(r['scope'], contrast)} "
                  f"{format_value(r['value'])}"
                  for _, r in part.iterrows()]
        output = (describe(part["metric"].iloc[0]).name,
                  " · ".join(values))

    return output


def module_line(findings: list[Finding], module: str, status: str) -> str:
    """One line on a tile: the findings of the module or a quiet line.

    Args:
        findings: Findings of the report.
        module: Module.
        status: Output of ``module_status``.

    Returns:
        The line.
    """
    # A fixed cut and an unusual percentile of the same topic give two
    # findings with one title; the tile names it once.
    titles = list(dict.fromkeys(f.title for f in findings
                                if f.module == module))
    result = ("; ".join(titles) + "." if titles
              else QUIET_LINES.get(status, ""))

    return result


def tiles_html(rows: pd.DataFrame, findings: list[Finding],
               contrast: tuple[str, str] | None) -> str:
    """HTML tiles, one per module, at the top of the report.

    Args:
        rows: Metric rows of the full samples.
        findings: Findings of the report.
        contrast: Conditions compared, or None.

    Returns:
        The grid of tiles.
    """
    tiles = []
    for module, _, _ in SECTIONS:
        status = module_status(rows, findings, module)
        name, values = headline(rows, module, contrast)
        head = (f"<div class='head'>{html.escape(name)}: <b>"
                f"{html.escape(values)}</b></div>" if name else "")
        tiles.append(
            f"<div class='tile {status}'><div class='thead'>"
            f"<a class='t' href='#{module}'>{MODULE_TITLES[module]}</a>"
            f"{help_link(module)}</div>{status_chip(status)}{head}"
            f"<div class='line'>"
            f"{html.escape(module_line(findings, module, status))}"
            f"</div></div>")
    result = f"<div class='tiles'>{''.join(tiles)}</div>"

    return result


def tiles_markdown(rows: pd.DataFrame, findings: list[Finding],
                   contrast: tuple[str, str] | None) -> str:
    """Markdown table with the status of every module.

    Args:
        rows: Metric rows of the full samples.
        findings: Findings of the report.
        contrast: Conditions compared, or None.

    Returns:
        The table.
    """
    lines = ["| Module | Status | Headline | Note |", "|---|---|---|---|"]
    for module, _, _ in SECTIONS:
        status = module_status(rows, findings, module)
        name, values = headline(rows, module, contrast)
        lines.append(f"| [{MODULE_TITLES[module]}](#{module}) | "
                     f"{STATUS[status][1]} {STATUS[status][0]} | "
                     f"{name + ': ' + values if name else ''} | "
                     f"{module_line(findings, module, status)} |")
    result = "\n".join(lines) + "\n"

    return result


def cell_html(row: pd.Series | None) -> str:
    """HTML of one cell of a compact table.

    Args:
        row: Metric row, or None when the metric lacks this scope.

    Returns:
        Value with its flag chip or its percentile badge; the reason is
        the tooltip.
    """
    if row is None:
        text = "<td></td>"
    else:
        reason = html.escape(str(row["reason"]), quote=True)
        if row["flag"] == "grey":
            inner = "<span class='na'>n/a</span>"
        elif row["flag"] in ("green", "amber", "red"):
            inner = (f"{format_value(row['value'])} "
                     f"{flag_chip(row['flag'])}")
        elif pd.notna(row["ref_percentile"]):
            badge = "pct ext" if is_extreme(row["ref_percentile"]) else "pct"
            inner = (f"{format_value(row['value'])} <span class='{badge}'>"
                     f"p{format_percentile(row['ref_percentile'])}"
                     f"</span>")
        else:
            inner = format_value(row["value"])
        text = f"<td class='num' title='{reason}'>{inner}</td>"
    result = text

    return result


def cell_markdown(row: pd.Series | None) -> str:
    """Markdown of one cell of a compact table.

    Args:
        row: Metric row, or None when the metric lacks this scope.

    Returns:
        Value with its flag or its percentile.
    """
    if row is None:
        text = ""
    elif row["flag"] == "grey":
        text = "n/a"
    elif row["flag"] in ("green", "amber", "red"):
        text = f"{format_value(row['value'])} **{row['flag']}**"
    elif pd.notna(row["ref_percentile"]):
        mark = "**" if is_extreme(row["ref_percentile"]) else ""
        text = (f"{format_value(row['value'])} "
                f"({mark}p{format_percentile(row['ref_percentile'])}"
                f"{mark})")
    else:
        text = format_value(row["value"])
    result = text

    return result


def compact_rows(rows: pd.DataFrame, scopes: list[str]
                 ) -> list[tuple[str, list[pd.Series | None]]]:
    """Rows of a compact table: one per metric, one cell per scope.

    Args:
        rows: Metric rows of one module (no recalculation).
        scopes: Scopes of the columns.

    Returns:
        (metric, cells) in order of first appearance.
    """
    table = []
    for metric in dict.fromkeys(rows["metric"]):
        part = rows[rows["metric"] == metric].set_index("scope")
        cells = [part.loc[s] if s in part.index else None for s in scopes]
        table.append((metric, cells))
    result = table

    return result


def track_cell(cells: list[pd.Series | None],
               colours: dict[str, str],
               contrast: tuple[str, str] | None) -> str:
    """Cell with the percentile track of a metric, or its cuts.

    Args:
        cells: Rows of the metric per scope (None where missing).
        colours: Output of ``plots.condition_colours``.
        contrast: Conditions compared, or None.

    Returns:
        The cell.
    """
    present = [c for c in cells if c is not None]
    if present and present[0]["direction"] in ("high", "low"):
        inner = f"<span class='desc'>{cut_text(present[0])}</span>"
    else:
        # The rows are indexed by scope (see ``compact_rows``).
        points = [(c["ref_percentile"], scope_colour(c.name, colours),
                   c.name.startswith("contrast"),
                   column_label(c.name, contrast))
                  for c in present if pd.notna(c["ref_percentile"])]
        inner = percentile_track(points)
    result = f"<td>{inner}</td>"

    return result


def compact_html(rows: pd.DataFrame, conditions: list[str],
                 contrast: tuple[str, str] | None) -> str:
    """HTML compact table of one module.

    Args:
        rows: Metric rows of the module (no recalculation).
        conditions: Conditions of the dataset.
        contrast: Conditions compared, or None.

    Returns:
        The table: one row per metric, one value column per scope and
        a last column with the percentile track (or the fixed cuts).
    """
    colours = condition_colours(conditions)
    scopes = scope_columns(rows, conditions)
    head = "".join(f"<th class='num'>{html.escape(column_label(s, contrast))}"
                   f"</th>" for s in scopes)
    body = []
    for metric, cells in compact_rows(rows, scopes):
        entry = describe(metric)
        body.append(
            f"<tr><td><div class='name'>{html.escape(entry.name)}</div>"
            f"<div class='desc'>{html.escape(entry.measures)} "
            f"<code>{html.escape(metric)}</code></div></td>"
            + "".join(cell_html(c) for c in cells)
            + track_cell(cells, colours, contrast) + "</tr>")
    result = (f"<table class='compact'><thead><tr><th>Metric</th>{head}"
              f"<th>Percentile among references</th></tr></thead>"
              f"<tbody>{''.join(body)}</tbody></table>")

    return result


def legend_html(conditions: list[str],
                contrast: tuple[str, str] | None) -> str:
    """Legend of the percentile tracks.

    Args:
        conditions: Conditions of the dataset.
        contrast: Conditions compared, or None.

    Returns:
        The legend.
    """
    colours = condition_colours(conditions)
    items = [f"<span><i class='sw' style='background:{colours[c]}'></i>"
             f"{html.escape(c)}</span>" for c in conditions]
    items.append("<span><i class='sw' style='background:#0b0b0b'></i>"
                 "all samples</span>")
    if contrast is not None:
        items.append("<span><i class='sw d' style='background:#0b0b0b'>"
                     "</i>contrast</span>")
    items.append("<span><i class='sw band'></i>5 % most extreme of the "
                 "reference partitions</span>")
    result = f"<div class='legend'>{''.join(items)}</div>"

    return result


def compact_markdown(rows: pd.DataFrame, conditions: list[str],
                     contrast: tuple[str, str] | None) -> str:
    """Markdown compact table of one module.

    Args:
        rows: Metric rows of the module (no recalculation).
        conditions: Conditions of the dataset.
        contrast: Conditions compared, or None.

    Returns:
        The table.
    """
    scopes = scope_columns(rows, conditions)
    lines = ["| Metric | " + " | ".join(column_label(s, contrast)
                                         for s in scopes) + " |",
             "|---|" + "---:|" * len(scopes)]
    for metric, cells in compact_rows(rows, scopes):
        lines.append(f"| {describe(metric).name} | "
                     + " | ".join(cell_markdown(c) for c in cells) + " |")
    result = "\n".join(lines) + "\n"

    return result


def cut_rows(features: pd.DataFrame) -> pd.DataFrame:
    """Rows of the metrics with fixed cuts.

    Args:
        features: Flagged metric rows.

    Returns:
        The rows of the full samples whose metric has a cut, worst
        flag first.
    """
    rows = main_rows(features)
    rows = rows[rows["direction"].isin(["high", "low"])]
    rank = rows["flag"].map({f: i for i, f in enumerate(FLAG_ORDER)})
    result = rows.assign(rank=rank).sort_values("rank", kind="stable")

    return result


def cuts_html(features: pd.DataFrame) -> str:
    """HTML table of the checks with fixed cuts.

    Args:
        features: Flagged metric rows.

    Returns:
        The table.
    """
    body = []
    for _, row in cut_rows(features).iterrows():
        body.append(
            f"<tr><td><div class='name'>"
            f"{html.escape(describe(row['metric']).name)}</div></td>"
            f"<td class='num'>{format_value(row['value'])}</td>"
            f"<td>{flag_chip(row['flag'])}</td>"
            f"<td class='desc'>{cut_text(row)}</td>"
            f"<td class='desc'>{html.escape(str(row['reason']))}</td>"
            f"</tr>")
    result = ("<table><thead><tr><th>Check</th><th class='num'>Value</th>"
              "<th>Flag</th><th>Cuts</th><th>Detail</th></tr></thead>"
              f"<tbody>{''.join(body)}</tbody></table>")

    return result


def cuts_markdown(features: pd.DataFrame) -> str:
    """Markdown table of the checks with fixed cuts.

    Args:
        features: Flagged metric rows.

    Returns:
        The table.
    """
    lines = ["| Check | Value | Flag | Cuts | Detail |",
             "|---|---:|---|---|---|"]
    for _, row in cut_rows(features).iterrows():
        detail = str(row["reason"]).replace("|", "/")
        lines.append(f"| {describe(row['metric']).name} | "
                     f"{format_value(row['value'])} | {row['flag']} | "
                     f"{cut_text(row)} | {detail} |")
    result = "\n".join(lines) + "\n"

    return result


def without_rows(features: pd.DataFrame) -> pd.DataFrame:
    """Recalculated rows without outlier samples, next to the originals.

    Args:
        features: Flagged metric rows.

    Returns:
        Rows with ``metric``, ``scope``, ``value``, ``ref_percentile``
        and ``original`` (value with every sample).
    """
    rows = features[features["scope"].str.contains("/without:",
                                                   regex=False)]
    full = main_rows(features).set_index(["metric", "scope"])["value"]
    heads = rows["scope"].str.split("/").str[0]
    original = [full.get((m, h)) for m, h in zip(rows["metric"], heads,
                                                  strict=True)]
    result = rows.assign(original=original)

    return result


def without_html(features: pd.DataFrame) -> str:
    """HTML table of the recalculation without outlier samples.

    Args:
        features: Flagged metric rows.

    Returns:
        The table, or a sentence when no sample was left out.
    """
    rows = without_rows(features)
    if rows.empty:
        text = "<p class='note'>No sample was left out.</p>"
    else:
        body = []
        for _, row in rows.iterrows():
            pct = (f"p{format_percentile(row['ref_percentile'])}"
                   if pd.notna(row["ref_percentile"]) else "")
            body.append(
                f"<tr><td>{html.escape(describe(row['metric']).name)}</td>"
                f"<td>{html.escape(scope_label(row['scope']))}</td>"
                f"<td class='num'>{format_value(row['original'])}</td>"
                f"<td class='num'>{format_value(row['value'])}</td>"
                f"<td class='num'>{pct}</td></tr>")
        text = ("<table><thead><tr><th>Metric</th><th>Scope</th>"
                "<th class='num'>All samples</th><th class='num'>Without"
                "</th><th class='num'>Percentile without</th></tr>"
                f"</thead><tbody>{''.join(body)}</tbody></table>")
    result = text

    return result


def full_html(features: pd.DataFrame) -> str:
    """HTML table of every row of ``qc_features.tsv``.

    Args:
        features: Flagged metric rows.

    Returns:
        The table.
    """
    body = []
    for _, row in features.iterrows():
        pct = (format_percentile(row["ref_percentile"])
               if pd.notna(row["ref_percentile"]) else "")
        body.append(
            f"<tr><td><code>{html.escape(row['metric'])}</code></td>"
            f"<td>{html.escape(row['scope'])}</td>"
            f"<td class='num'>{format_value(row['value'])}</td>"
            f"<td>{row['flag']}</td><td class='num'>{pct}</td>"
            f"<td class='desc'>{html.escape(str(row['reason']))}</td></tr>")
    result = ("<table><thead><tr><th>metric</th><th>scope</th>"
              "<th class='num'>value</th><th>flag</th>"
              "<th class='num'>percentile</th><th>reason</th></tr></thead>"
              f"<tbody>{''.join(body)}</tbody></table>")

    return result


def full_markdown(features: pd.DataFrame) -> str:
    """Markdown table of every row of ``qc_features.tsv``.

    Args:
        features: Flagged metric rows.

    Returns:
        The table.
    """
    lines = ["| metric | scope | value | flag | percentile | reason |",
             "|---|---|---:|---|---:|---|"]
    for _, row in features.iterrows():
        pct = (format_percentile(row["ref_percentile"])
               if pd.notna(row["ref_percentile"]) else "")
        reason = str(row["reason"]).replace("|", "/")
        lines.append(f"| {row['metric']} | {row['scope']} | "
                     f"{format_value(row['value'])} | {row['flag']} | "
                     f"{pct} | {reason} |")
    result = "\n".join(lines) + "\n"

    return result


def finding_html(finding: Finding) -> str:
    """HTML card of one finding.

    Args:
        finding: Finding.

    Returns:
        The card: what is seen, why it matters and what to do side by
        side, with links to the section and to the guide.
    """
    action = finding.action or "Nothing specific; keep it in mind."
    columns = (("What we see", finding.evidence),
               ("Why it matters", finding.meaning),
               ("What to do", action))
    grid = "".join(f"<div><div class='k'>{k}</div><p>{html.escape(v)}</p>"
                   f"</div>" for k, v in columns)
    title = MODULE_TITLES.get(finding.module, finding.module)
    result = (f"<div class='finding {finding.level}'>"
              f"<div class='ftitle'>{status_chip(finding.level)} "
              f"{html.escape(finding.title)}<a class='go' "
              f"href='#{finding.module}'>see {html.escape(title)} →</a>"
              f"{help_link(finding.module)}</div>"
              f"<div class='fgrid'>{grid}</div></div>")

    return result


def facts(result: QcResult, dataset_name: str, n_partitions: int
          ) -> list[tuple[str, str]]:
    """Facts shown at the top of both reports.

    Args:
        result: Result of the QC.
        dataset_name: Name of the input folder.
        n_partitions: Reference partitions of the same technology.

    Returns:
        (label, text) pairs.
    """
    sizes = result.samples["condition"].value_counts().sort_index()
    groups = " · ".join(f"{c}: {n}" for c, n in sizes.items())
    contrast = (" vs ".join(result.contrast) if result.contrast
                else "none (signal density skipped)")
    counts = result.features["flag"].value_counts()
    flags = ", ".join(f"{counts.get(f, 0)} {f}"
                      for f in ("red", "amber", "green"))
    output = [("Dataset", dataset_name),
              ("Reads", result.reads),
              ("Replicates", groups),
              ("Contrast", contrast),
              ("Fixed cuts", flags),
              ("References", f"{n_partitions} {result.reads}-read null "
                             f"partitions")]

    return output


def findings_note(findings: list[Finding]) -> str:
    """Sentence under the findings.

    Args:
        findings: Findings of the report.

    Returns:
        The note.
    """
    unusual = [f for f in findings if f.level == "unusual"]
    text = ("Red and amber come from fixed cuts of the literature. "
            "Unusual means that a group of metrics lies in the 5 % most "
            "extreme of the reference null partitions; it describes the "
            "dataset and does not predict that a method will fail.")
    if not unusual:
        text += (" No group of metrics without cuts lies outside the "
                 "central 90 % of the reference partitions.")
    result = text

    return result


def write_markdown(result: QcResult, figures: dict, findings: list[Finding],
                   out_dir: Path, dataset_name: str,
                   n_partitions: int) -> None:
    """Static report with PNG figures.

    Args:
        result: Result of the QC.
        figures: Output of ``plots.all_figures``.
        findings: Findings of the report.
        out_dir: Output folder.
        dataset_name: Name of the input folder.
        n_partitions: Reference partitions of the same technology.
    """
    plot_dir = out_dir / "qc_plots"
    plot_dir.mkdir(exist_ok=True)
    for key, (static, _) in figures.items():
        static.savefig(plot_dir / f"{key}.png", dpi=DPI)
        plt.close(static)
    conditions = list(result.fits)
    rows = main_rows(result.features)
    parts = [f"# diuQC report: {dataset_name}\n",
             f"*diuQC ({TOOL_NAME}) {__version__}. How to read every "
             f"section, with simulated good and bad examples: "
             f"[{GUIDE_FILE}]({GUIDE_FILE}).*\n"]
    parts += [f"**{label}:** {text}  " for label, text in
              facts(result, dataset_name, n_partitions)]
    parts.append("\n## At a glance\n")
    parts.append(tiles_markdown(rows, findings, result.contrast))
    parts.append("## 1. Findings\n")
    order = sorted(findings, key=lambda f: LEVELS.index(f.level))
    for finding in order:
        parts.append(f"### [{finding.level}] {finding.title}\n")
        parts.append(f"- *What we see:* {finding.evidence}")
        parts.append(f"- *Why it matters:* {finding.meaning}")
        if finding.action:
            parts.append(f"- *What to do:* {finding.action}")
        parts.append("")
    parts.append(f"_{findings_note(findings)}_\n")
    parts.append(f"## 2. Checks with fixed cuts "
                 f"([?]({GUIDE_FILE}#cuts))\n")
    parts.append(cuts_markdown(result.features))
    for number, (module, module_keys, text) in enumerate(SECTIONS, 3):
        title = MODULE_TITLES[module]
        parts.append(f"## {number}. {title} "
                     f"([?]({GUIDE_FILE}#{module}))\n\n{text}\n")
        parts += [f"![{title}](qc_plots/{key}.png)\n"
                  for key in module_keys]
        shown, folded = split_rows(rows[rows["module"] == module], module)
        if not shown.empty:
            parts.append(compact_markdown(shown, conditions,
                                          result.contrast))
        if not folded.empty:
            note = folded_note(folded, result.contrast)
            parts.append(f"{note} {folded['metric'].nunique()} more "
                         f"metrics of this module are in the appendix.\n")
    parts.append("## Appendix\n")
    parts.append(f"### Where the dataset lies ([?]({GUIDE_FILE}"
                 f"#percentiles))\n\n{PERCENTILE_TEXT}\n")
    parts.append("![Where the dataset lies](qc_plots/percentiles.png)\n")
    parts.append("### All metrics\n")
    parts.append("Values in parentheses are percentiles among the "
                 "reference partitions (pNN).\n")
    parts.append(full_markdown(result.features))
    write_text(out_dir / "qc_report.md", "\n".join(parts))


def side_index(rows: pd.DataFrame, findings: list[Finding]) -> str:
    """Side index of the report, with the status dot of every module.

    Args:
        rows: Metric rows of the full samples.
        findings: Findings of the report.

    Returns:
        The inner HTML of the index.
    """
    links = ["<a href='#glance'>At a glance</a>",
             "<a href='#findings'>Findings</a>",
             "<a href='#cuts'>Checks with fixed cuts</a>",
             "<div class='group'>Modules</div>"]
    for module, _, _ in SECTIONS:
        status = module_status(rows, findings, module)
        links.append(f"<a href='#{module}'><i class='dot {status}'></i>"
                     f"{MODULE_TITLES[module]}</a>")
    links += ["<div class='group'>More</div>",
              "<a href='#appendix'>Appendix</a>",
              f"<a href='#{PANEL_PREFIX}findings'>Reading guide ?</a>"]
    result = "".join(links)

    return result


def write_html(result: QcResult, figures: dict, findings: list[Finding],
               out_dir: Path, dataset_name: str, n_partitions: int) -> None:
    """Interactive report, self-contained.

    Args:
        result: Result of the QC.
        figures: Output of ``plots.all_figures``.
        findings: Findings of the report.
        out_dir: Output folder.
        dataset_name: Name of the input folder.
        n_partitions: Reference partitions of the same technology.
    """
    config = {"displaylogo": False,
              "toImageButtonOptions": {"format": "svg"}}
    # plotly.js goes into the first figure of the page only.
    keys = [k for _, ks, _ in SECTIONS for k in ks] + ["percentiles"]
    divs = {key: "<div class='plot'>" + figures[key][1].to_html(
        full_html=False, config=config, include_plotlyjs=i == 0)
        + "</div>" for i, key in enumerate(keys)}
    conditions = list(result.fits)
    rows = main_rows(result.features)
    order = sorted(findings, key=lambda f: LEVELS.index(f.level))
    fact_html = "".join(f"<div>{html.escape(label)}<b>{html.escape(text)}"
                        f"</b></div>" for label, text in
                        facts(result, dataset_name, n_partitions))
    legend = legend_html(conditions, result.contrast)
    parts = [f"<h1>{html.escape(dataset_name)}</h1>",
             "<p class='lead'>Quality control of an isoform count matrix "
             "before differential isoform usage. Press <b>?</b> on any "
             "tile or section to see how a good and a bad result look."
             "</p>",
             f"<div class='facts'>{fact_html}</div>",
             "<div id='glance'>",
             tiles_html(rows, findings, result.contrast), "</div>",
             "<section id='findings'>",
             section_head(1, "findings", "Findings", None),
             "".join(finding_html(f) for f in order)
             or "<p class='note'>No finding.</p>",
             f"<p class='note'>{html.escape(findings_note(findings))}</p>"
             "</section>",
             "<section id='cuts'>",
             section_head(2, "cuts", "Checks with fixed cuts", None),
             "<p class='note'>The only metrics with cuts, taken from the "
             "literature or from the frozen DIU method. Hover a value in "
             "the tables below to read its detail.</p>",
             cuts_html(result.features), "</section>"]
    for number, (module, module_keys, text) in enumerate(SECTIONS, 3):
        status = module_status(rows, findings, module)
        parts.append(f"<section id='{module}'>"
                     + section_head(number, module, MODULE_TITLES[module],
                                    status)
                     + f"<p class='note'>{html.escape(text)}</p>")
        parts += [divs[key] for key in module_keys]
        shown, folded = split_rows(rows[rows["module"] == module], module)
        if not shown.empty:
            parts.append(legend + compact_html(shown, conditions,
                                               result.contrast))
        if not folded.empty:
            note = folded_note(folded, result.contrast)
            parts.append(
                (f"<p class='note'>{html.escape(note)}</p>" if note
                 else "")
                + f"<details><summary>{folded['metric'].nunique()} more "
                  f"metrics of this module</summary>"
                + compact_html(folded, conditions, result.contrast)
                + "</details>")
        parts.append("</section>")
    parts += ["<section id='appendix'>",
              section_head(len(SECTIONS) + 3, "percentiles", "Appendix",
                           None),
              "<h3>Where the dataset lies</h3>",
              f"<p class='note'>{html.escape(PERCENTILE_TEXT)}</p>",
              divs["percentiles"],
              "<details><summary>Metrics recalculated without the outlier "
              "samples</summary>", without_html(result.features),
              "</details><details><summary>All metrics "
              "(qc_features.tsv)</summary>", full_html(result.features),
              "</details></section>"]
    document = page(f"diuQC · {dataset_name}", side_index(rows, findings),
                    "".join(parts) + guide_panels(),
                    (f"#{PANEL_PREFIX}findings", "Reading guide ?"))
    write_text(out_dir / "qc_report.html", document)


def write_outputs(result: QcResult, out_dir: Path, dataset_name: str,
                  references: pd.DataFrame | None = None) -> None:
    """Write the tables, both reports and the reading guide.

    Args:
        result: Result of the QC.
        out_dir: Output folder (created).
        dataset_name: Name of the input folder.
        references: Reference values; those of the package when None.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    result.features.to_csv(out_dir / "qc_features.tsv", sep="\t",
                           index=False)
    result.samples.to_csv(out_dir / "qc_samples.tsv", sep="\t",
                          index_label="sample")
    refs = references if references is not None else load_references()
    n_partitions = int(refs.loc[refs["reads"] == result.reads,
                                "dataset"].nunique())
    findings = all_findings(result.features, result.reads, n_partitions)
    figures = all_figures(result, refs)
    write_html(result, figures, findings, out_dir, dataset_name,
               n_partitions)
    write_markdown(result, figures, findings, out_dir, dataset_name,
                   n_partitions)
    write_guide(out_dir)
