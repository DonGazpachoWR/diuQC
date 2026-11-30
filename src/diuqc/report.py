"""
report.py

Outputs of diuqc: ``qc_features.tsv``, ``qc_samples.tsv``, the static
report ``qc_report.md`` with its figures in ``qc_plots/`` and the
interactive ``qc_report.html`` (plotly, with plotly.js embedded so it
opens without a connection). Both reports come from the same list of
sections; the red and amber flags go first and there is no global
verdict.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import html
from importlib import resources
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from diuqc import __version__
from diuqc.flags import FLAG_ORDER
from diuqc.io import write_text
from diuqc.pipeline import QcResult
from diuqc.plots import FLAG_COLOURS, all_figures

# Sections of the report: title, module whose metrics are listed (or
# None), figure key (or None) and the question the section answers.
SECTIONS = (
    ("Summary", None, "flags",
     "Flag of every metric in every scope. Red and amber flags are "
     "listed first; there is no global verdict."),
    ("Where the dataset lies", None, "references",
     "Value of every flagged metric (diamond) against the reference "
     "datasets (grey points) and the bands of the cuts."),
    ("Design", "design", None,
     "Replicates, covariates associated with the condition and library "
     "size confounded with it."),
    ("Depth", "depth", "saturation",
     "Depth of the units, testable universe and whether more reads "
     "would add testable units."),
    ("Variance", "variance", "rho_depth",
     "Overdispersion of the usage against depth; red points are units "
     "off the trend."),
    ("Hidden structure", "structure", "structure",
     "Principal components of the residuals within each condition "
     "against permutations."),
    ("Outliers", "outliers", "samples",
     "Residual spread of every sample; red samples are above the "
     "fence."),
    ("Genetic effect", "genetic", None,
     "Units whose usage splits the replicates into two clusters."),
    ("Quantifier", "quantifier", None,
     "Signature of the quantifier: ties, fractional counts, isoform "
     "classes."),
    ("Calibration", "calibration", "null_splits",
     "P-values of null splits within each condition; a flat histogram "
     "at density 1 is calibrated."),
    ("Signal density", "density", None,
     "Empirical null of the contrast (the only module that uses it)."),
)
# Columns of the metric tables of the report.
TABLE_COLUMNS = ("metric", "scope", "value", "flag", "reason")
# Resolution of the static figures.
DPI = 150


def load_references(path: Path | None = None) -> pd.DataFrame:
    """Values of the metrics in the reference datasets.

    Args:
        path: reference_features.tsv to use; the package one when None.

    Returns:
        The table.
    """
    source = (path if path is not None else resources.files("diuqc")
              / "data" / "reference_features.tsv")
    result = pd.read_csv(source, sep="\t")

    return result


def sorted_rows(features: pd.DataFrame, module: str | None
                ) -> pd.DataFrame:
    """Rows of a section, worst flag first.

    Args:
        features: Flagged metric rows.
        module: Module of the section; None for the summary (red and
            amber rows of every module).

    Returns:
        The rows with ``TABLE_COLUMNS``.
    """
    if module is None:
        rows = features[features["flag"].isin(["red", "amber"])]
    else:
        rows = features[features["module"] == module]
    rank = rows["flag"].map({f: i for i, f in enumerate(FLAG_ORDER)})
    result = rows.assign(rank=rank).sort_values(
        "rank", kind="stable")[list(TABLE_COLUMNS)]

    return result


def format_value(value: float) -> str:
    """Text of a value in a table.

    Args:
        value: Number or NaN.

    Returns:
        Four significant digits, or a dash.
    """
    result = "–" if pd.isna(value) else f"{value:.4g}"

    return result


def markdown_table(rows: pd.DataFrame) -> str:
    """Markdown table of metric rows.

    Args:
        rows: Rows with ``TABLE_COLUMNS``.

    Returns:
        The table, or a sentence when there are no rows.
    """
    if rows.empty:
        text = "_No rows._\n"
    else:
        lines = ["| " + " | ".join(TABLE_COLUMNS) + " |",
                 "|" + "---|" * len(TABLE_COLUMNS)]
        for _, row in rows.iterrows():
            cells = [row["metric"], row["scope"],
                     format_value(row["value"]), row["flag"],
                     str(row["reason"]).replace("|", "/")]
            lines.append("| " + " | ".join(cells) + " |")
        text = "\n".join(lines) + "\n"
    result = text

    return result


def html_table(rows: pd.DataFrame) -> str:
    """HTML table of metric rows with coloured flags.

    Args:
        rows: Rows with ``TABLE_COLUMNS``.

    Returns:
        The table, or a sentence when there are no rows.
    """
    if rows.empty:
        text = "<p><em>No rows.</em></p>"
    else:
        head = "".join(f"<th>{c}</th>" for c in TABLE_COLUMNS)
        body = []
        for _, row in rows.iterrows():
            colour = FLAG_COLOURS[row["flag"]]
            body.append(
                f"<tr><td>{html.escape(row['metric'])}</td>"
                f"<td>{html.escape(row['scope'])}</td>"
                f"<td class='num'>{format_value(row['value'])}</td>"
                f"<td><span class='flag' style='background:{colour}'>"
                f"{row['flag']}</span></td>"
                f"<td>{html.escape(str(row['reason']))}</td></tr>")
        text = (f"<table><thead><tr>{head}</tr></thead><tbody>"
                + "".join(body) + "</tbody></table>")
    result = text

    return result


def header_lines(result: QcResult, dataset_name: str) -> list[str]:
    """Facts shown at the top of both reports.

    Args:
        result: Result of the QC.
        dataset_name: Name of the input folder.

    Returns:
        Sentences.
    """
    counts = result.features["flag"].value_counts()
    tally = ", ".join(f"{counts.get(f, 0)} {f}" for f in FLAG_ORDER)
    sizes = result.samples["condition"].value_counts().sort_index()
    groups = ", ".join(f"{c} ({n})" for c, n in sizes.items())
    contrast = (" vs ".join(result.contrast) if result.contrast
                else "none (the signal-density module is skipped)")
    lines = [f"Dataset: {dataset_name}; {result.reads} reads; diuqc "
             f"{__version__}.",
             f"Conditions and replicates: {groups}. Contrast: "
             f"{contrast}.",
             f"Flags: {tally}."]
    output = lines

    return output


def write_markdown(result: QcResult, figures: dict, out_dir: Path,
                   dataset_name: str) -> None:
    """Static report with PNG figures.

    Args:
        result: Result of the QC.
        figures: Output of ``plots.all_figures``.
        out_dir: Output folder.
        dataset_name: Name of the input folder.
    """
    plot_dir = out_dir / "qc_plots"
    plot_dir.mkdir(exist_ok=True)
    parts = [f"# diuqc report: {dataset_name}\n"]
    parts += [line + "  " for line in header_lines(result, dataset_name)]
    for number, (title, module, key, text) in enumerate(SECTIONS, 1):
        parts.append(f"\n## {number}. {title}\n\n{text}\n")
        if key is not None:
            figures[key][0].savefig(plot_dir / f"{key}.png", dpi=DPI)
            parts.append(f"![{title}](qc_plots/{key}.png)\n")
        if number != 2:
            parts.append(markdown_table(sorted_rows(result.features,
                                                    module)))
    write_text(out_dir / "qc_report.md", "\n".join(parts))
    for static, _ in figures.values():
        plt.close(static)


def html_page(body: str, title: str) -> str:
    """HTML document around the report body.

    Args:
        body: Inner HTML.
        title: Title of the page.

    Returns:
        The document.
    """
    style = (
        ":root{--bg:#ffffff;--fg:#1f2937;--muted:#6b7280;--line:#e5e7eb}"
        "@media (prefers-color-scheme: dark){:root{--bg:#111827;"
        "--fg:#e5e7eb;--muted:#9ca3af;--line:#374151}}"
        "body{background:var(--bg);color:var(--fg);font-family:system-ui,"
        "sans-serif;max-width:1100px;margin:0 auto;padding:16px}"
        "h1{font-size:1.5rem}h2{font-size:1.2rem;margin-top:2rem;"
        "border-bottom:1px solid var(--line)}p.note{color:var(--muted)}"
        "table{border-collapse:collapse;width:100%;font-size:.85rem}"
        "th,td{border-bottom:1px solid var(--line);padding:4px 6px;"
        "text-align:left;vertical-align:top}td.num{text-align:right;"
        "font-variant-numeric:tabular-nums}.flag{padding:1px 6px;"
        "border-radius:4px;color:#111}"
        ".plot{background:#fff;border-radius:6px;margin:8px 0}")
    result = (f"<!doctype html><html lang='en'><head><meta charset="
              f"'utf-8'><meta name='viewport' content='width=device-"
              f"width,initial-scale=1'><title>{html.escape(title)}"
              f"</title><style>{style}</style></head><body>{body}"
              f"</body></html>")

    return result


def write_html(result: QcResult, figures: dict, out_dir: Path,
               dataset_name: str) -> None:
    """Interactive report, self-contained.

    Args:
        result: Result of the QC.
        figures: Output of ``plots.all_figures``.
        out_dir: Output folder.
        dataset_name: Name of the input folder.
    """
    parts = [f"<h1>diuqc report: {html.escape(dataset_name)}</h1>"]
    parts += [f"<p>{html.escape(line)}</p>"
              for line in header_lines(result, dataset_name)]
    first = True
    for number, (title, module, key, text) in enumerate(SECTIONS, 1):
        parts.append(f"<h2>{number}. {html.escape(title)}</h2>"
                     f"<p class='note'>{html.escape(text)}</p>")
        if key is not None:
            div = figures[key][1].to_html(full_html=False,
                                          include_plotlyjs=first)
            parts.append(f"<div class='plot'>{div}</div>")
            first = False
        if number != 2:
            parts.append(html_table(sorted_rows(result.features, module)))
    write_text(out_dir / "qc_report.html",
               html_page("".join(parts), f"diuqc {dataset_name}"))


def write_outputs(result: QcResult, out_dir: Path, dataset_name: str,
                  references: pd.DataFrame | None = None) -> None:
    """Write the tables and both reports.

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
    figures = all_figures(result, refs)
    write_html(result, figures, out_dir, dataset_name)
    write_markdown(result, figures, out_dir, dataset_name)
