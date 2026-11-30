"""
plots.py

Figures of the diuQC report, in two renderers that share the data:
matplotlib for the static report (PNG files next to ``qc_report.md``)
and plotly for the interactive one (``qc_report.html``). Every module
of the report has its figure, the same kind of figure that the reading
guide shows with simulated data: the design (library size and
covariates per condition), depth saturation, rho against depth and
its distribution per condition, hidden structure, samples, units that
split into clusters, tied isoforms, null splits (with the level that
is typical among the references) and the z-scores of the contrast;
the appendix adds where the dataset lies among the reference null
partitions.

Colour has one job per kind of mark: each condition keeps one
categorical colour in every figure, the colours of the flags are used
only for flags, and reference or background marks are grey.

Version: 0.3
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.colors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import plotly.graph_objects as go  # noqa: E402
from plotly.subplots import make_subplots  # noqa: E402

from diuqc.density import DENSE_PI0, DENSE_SIGMA  # noqa: E402
from diuqc.findings import EXTREME_PERCENTILE, format_value, main_rows  # noqa: E402,E501
from diuqc.genetic import bimodal_units, cluster_size  # noqa: E402
from diuqc.glossary import MODULE_TITLES, describe, scope_label  # noqa: E402
from diuqc.pipeline import QcResult  # noqa: E402
from diuqc.quantifier import tie_cut  # noqa: E402
from diuqc.units import GroupFit  # noqa: E402
from diuqc.variance import dispersion_outliers  # noqa: E402

# Ink and chrome (validated reference palette of the dataviz method).
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
BAND = "#f0efec"
# Categorical colours of the conditions, in fixed order (the first
# three pass every colour-vision check for scatter plots).
SERIES = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4",
          "#008300", "#6250d6", "#e34948")
# Colour of every flag (status colours, never used for a series).
FLAG_COLOURS = {"green": "#0ca30c", "amber": "#fab219", "red": "#d03b3b",
                "info": MUTED, "grey": AXIS}
# Marker of every level of a covariate in the PCA.
PLOTLY_SYMBOLS = ("circle", "square", "diamond", "triangle-up", "cross",
                  "x", "star", "pentagon")
MPL_SYMBOLS = ("o", "s", "D", "^", "P", "X", "*", "p")
# Width of a static figure in inches and height per row of panels.
FIG_WIDTH = 9.0
PANEL_HEIGHT = 3.2
# Bins of the p-value histogram.
P_BINS = 20
# Units drawn in the interactive rho figure: a random sample of those
# on the trend and of those off it (all units go into the static one).
MAX_ON_TREND = 4000
MAX_OFF_TREND = 1500
# Points of the trend line in the interactive rho figure.
TREND_POINTS = 200
# Seed of the sampling of units.
SEED = 0
# Largest number of covariates drawn against the condition.
MAX_COVARIATE_PANELS = 3
# Lightest grey of the levels of a covariate.
LEVEL_LIGHT = "#d9d8d0"
# Bins of log10 rho in the distribution of rho per condition.
RHO_BINS = np.linspace(-4.0, 0.5, 46)
# Largest number of example units per condition in the genetic figure.
MAX_GENETIC_UNITS = 8
# Range and bins of the histogram of the z-scores of the contrast.
Z_RANGE = 8.0
Z_BINS = 81
# Upper edge of the first bin of the p-value histogram, where the
# level typical of the references is drawn.
FIRST_BIN = 1 / P_BINS
# Style of the static figures.
STATIC_STYLE = {
    "font.family": "sans-serif", "font.size": 8,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK_2,
    "axes.titlesize": 9, "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.labelcolor": INK_2, "ytick.labelcolor": INK_2,
    "legend.frameon": False, "figure.facecolor": "white",
    "savefig.facecolor": "white", "axes.axisbelow": True}
# Layout shared by every interactive figure.
LAYOUT = {
    "font": {"family": "system-ui, -apple-system, 'Segoe UI', "
                       "sans-serif", "size": 12, "color": INK_2},
    "paper_bgcolor": "rgba(0,0,0,0)", "plot_bgcolor": "rgba(0,0,0,0)",
    "colorway": list(SERIES), "hoverlabel": {"bgcolor": "white",
                                             "font": {"color": INK}},
    "legend": {"orientation": "h", "yanchor": "bottom", "y": 1.02,
               "xanchor": "left", "x": 0},
    "margin": {"l": 10, "r": 10, "t": 40, "b": 10}}
# Axes shared by every interactive figure.
AXES = {"gridcolor": GRID, "linecolor": AXIS, "zeroline": False,
        "ticks": "outside", "tickcolor": AXIS, "showline": True}


def condition_colours(conditions: list[str]) -> dict[str, str]:
    """Colour of every condition, in the order of the conditions.

    Args:
        conditions: Conditions of the dataset.

    Returns:
        Condition -> colour (the slots repeat past eight).
    """
    result = {c: SERIES[i % len(SERIES)] for i, c in enumerate(conditions)}

    return result


def scope_symbol(scope: str) -> tuple[str, str]:
    """Marker of a scope in the percentile figure.

    Args:
        scope: Scope of ``qc_features.tsv``.

    Returns:
        Plotly and matplotlib symbols: a diamond for the contrast, a
        circle otherwise.
    """
    result = (("diamond", "D") if scope.startswith("contrast")
              else ("circle", "o"))

    return result


def scope_colour(scope: str, colours: dict[str, str]) -> str:
    """Colour of the marks of a scope.

    Args:
        scope: Scope of ``qc_features.tsv``.
        colours: Output of ``condition_colours``.

    Returns:
        The colour of its condition, or ink for the whole dataset and
        the contrast.
    """
    head = scope.split("/")[0]
    result = colours.get(head.removeprefix("group:"), INK)

    return result


def styled(fig: go.Figure, height: int) -> go.Figure:
    """Apply the shared layout to an interactive figure.

    Args:
        fig: Figure.
        height: Height in pixels.

    Returns:
        The same figure.
    """
    fig.update_layout(height=height, **LAYOUT)
    fig.update_xaxes(**AXES)
    fig.update_yaxes(**AXES)
    fig.update_annotations(font={"size": 13, "color": INK})
    result = fig

    return result


def percentile_data(features: pd.DataFrame) -> pd.DataFrame:
    """Metrics with a percentile among the reference partitions.

    Args:
        features: Flagged metric rows.

    Returns:
        One row per metric and scope (no recalculation without a
        sample) with ``module``, ``name``, ``measures``, ``label``
        (readable scope) and the columns of ``features``, ordered by
        module and by first appearance of the metric.
    """
    rows = main_rows(features)
    rows = rows[rows["ref_percentile"].notna()].copy()
    entries = rows["metric"].map(describe)
    rows["name"] = entries.map(lambda e: e.name)
    rows["measures"] = entries.map(lambda e: e.measures)
    rows["label"] = rows["scope"].map(scope_label)
    module_rank = {m: i for i, m in enumerate(MODULE_TITLES)}
    first = {m: i for i, m in enumerate(dict.fromkeys(rows["metric"]))}
    rows["module_rank"] = rows["module"].map(module_rank).fillna(99)
    rows["metric_rank"] = rows["metric"].map(first)
    result = rows.sort_values(["module_rank", "metric_rank"],
                              kind="stable").drop(
        columns=["module_rank", "metric_rank"]).reset_index(drop=True)

    return result


def percentile_rows(data: pd.DataFrame) -> list[tuple[str, str, bool]]:
    """Rows of the percentile figure, with a header row per module.

    Args:
        data: Output of ``percentile_data``.

    Returns:
        (module, metric or "", is_header) from top to bottom.
    """
    rows = []
    for module in dict.fromkeys(data["module"]):
        rows.append((module, "", True))
        for metric in dict.fromkeys(data.loc[data["module"] == module,
                                             "metric"]):
            rows.append((module, metric, False))
    result = rows

    return result


def static_percentiles(data: pd.DataFrame, colours: dict[str, str]
                       ) -> plt.Figure:
    """Figure 1, static: percentile of every metric among references.

    Args:
        data: Output of ``percentile_data``.
        colours: Output of ``condition_colours``.

    Returns:
        The figure.
    """
    rows = percentile_rows(data)
    height = max(2.5, 0.17 * len(rows) + 1.0)
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, height))
    position = {(m, k): i for i, (m, k, _) in enumerate(rows)}
    for start, end in ((0, EXTREME_PERCENTILE),
                       (100 - EXTREME_PERCENTILE, 100)):
        ax.axvspan(start, end, color=BAND, lw=0, zorder=0)
    for label in dict.fromkeys(data["label"]):
        part = data[data["label"] == label]
        y = [position[(m, k)] for m, k in zip(part["module"],
                                              part["metric"], strict=True)]
        ax.scatter(part["ref_percentile"], y, s=22, zorder=3,
                   marker=scope_symbol(part["scope"].iloc[0])[1],
                   color=scope_colour(part["scope"].iloc[0], colours),
                   edgecolor="white", linewidth=0.8, label=label)
    labels = [MODULE_TITLES.get(m, m) if header else describe(k).name
              for m, k, header in rows]
    ax.set_yticks(range(len(rows)), labels)
    for tick, (_, _, header) in zip(ax.get_yticklabels(), rows,
                                    strict=True):
        if header:
            tick.set_fontweight("bold")
            tick.set_color(INK)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xlim(-2, 102)
    ax.set_xticks([0, 5, 25, 50, 75, 95, 100])
    ax.set_xlabel("percentile among the reference null partitions")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0),
              ncol=4, fontsize=7)
    if data.empty:
        ax.text(50, 0, "No metric has reference values", ha="center")
    fig.tight_layout()
    result = fig

    return result


def interactive_percentiles(data: pd.DataFrame, colours: dict[str, str]
                            ) -> go.Figure:
    """Figure 1, interactive: percentile of every metric.

    Args:
        data: Output of ``percentile_data``.
        colours: Output of ``condition_colours``.

    Returns:
        The figure (hover shows value, percentile and meaning).
    """
    rows = [r for r in percentile_rows(data) if not r[2]]
    fig = go.Figure()
    # An empty first trace fixes the order of the categories: plotly
    # orders them by first appearance across the traces.
    order = [[MODULE_TITLES.get(m, m) for m, _, _ in rows],
             [describe(k).name for _, k, _ in rows]]
    fig.add_trace(go.Scatter(x=[None] * len(rows), y=order,
                             showlegend=False, hoverinfo="skip"))
    for start, end in ((0, EXTREME_PERCENTILE),
                       (100 - EXTREME_PERCENTILE, 100)):
        fig.add_vrect(x0=start, x1=end, fillcolor=BAND, line_width=0,
                      layer="below")
    for label in dict.fromkeys(data["label"]):
        part = data[data["label"] == label]
        custom = np.column_stack([
            part["name"], part["label"], part["value"].map(format_value),
            part["measures"], part["reason"].fillna("")])
        fig.add_trace(go.Scatter(
            x=part["ref_percentile"],
            y=[[MODULE_TITLES.get(m, m) for m in part["module"]],
               list(part["name"])],
            mode="markers", name=label, customdata=custom,
            marker={"size": 10, "line": {"color": "white", "width": 1.5},
                    "symbol": scope_symbol(part["scope"].iloc[0])[0],
                    "color": scope_colour(part["scope"].iloc[0], colours)},
            hovertemplate="<b>%{customdata[0]}</b> · %{customdata[1]}"
                          "<br>value %{customdata[2]}, percentile "
                          "%{x:.0f}<br>%{customdata[3]}<br>"
                          "<i>%{customdata[4]}</i><extra></extra>"))
    styled(fig, 22 * len(rows) + 140)
    fig.update_xaxes(range=[-2, 102],
                     tickvals=[0, 5, 25, 50, 75, 95, 100],
                     title_text="percentile among the reference null "
                                "partitions")
    fig.update_yaxes(autorange="reversed", showgrid=True)
    result = fig

    return result


def rho_data(result: QcResult, condition: str) -> pd.DataFrame:
    """Depth, rho, trend and dispersion outliers of one condition.

    Args:
        result: Result of the QC.
        condition: Condition.

    Returns:
        One row per unit with ``transcript``, ``depth``, ``rho``,
        ``trend`` and ``off_trend``.
    """
    fit = result.fits[condition]
    table = pd.DataFrame({"transcript": fit.units.transcripts,
                          "depth": fit.mean_t, "rho": fit.rho,
                          "trend": fit.trend,
                          "off_trend": dispersion_outliers(fit)})
    result_table = table

    return result_table


def rho_limits(table: pd.DataFrame) -> tuple[float, float]:
    """Vertical limits of a rho panel.

    Args:
        table: Output of ``rho_data``.

    Returns:
        Lower and upper limit: moment estimates below -0.05 and the
        top 0.5 % are clipped so that the bulk stays readable.
    """
    result = (-0.05, float(np.quantile(table["rho"], 0.995)))

    return result


def sample_units(table: pd.DataFrame) -> pd.DataFrame:
    """Random sample of the units for the interactive rho figure.

    Args:
        table: Output of ``rho_data``.

    Returns:
        Up to ``MAX_ON_TREND`` units on the trend and
        ``MAX_OFF_TREND`` off it.
    """
    rng = np.random.default_rng(SEED)
    parts = []
    for off, cap in ((False, MAX_ON_TREND), (True, MAX_OFF_TREND)):
        part = table[table["off_trend"] == off]
        keep = rng.choice(len(part), size=min(cap, len(part)),
                          replace=False)
        parts.append(part.iloc[np.sort(keep)])
    result = pd.concat(parts)

    return result


def outlier_reference(references: pd.DataFrame, reads: str
                      ) -> tuple[float, float] | None:
    """Share of units off the rho trend typical of the references.

    Args:
        references: Reference values of the package.
        reads: ``short`` or ``long``.

    Returns:
        Median and 95th percentile of ``disp_outlier_share`` among the
        reference partitions of the technology, or None.
    """
    result = metric_quantiles(references, "disp_outlier_share", reads,
                              (0.5, 0.95))

    return result


def rho_title(condition: str, off: np.ndarray,
              reference: tuple[float, float] | None,
              separator: str) -> str:
    """Title of a rho panel: share of units off the trend.

    Args:
        condition: Condition of the panel.
        off: Whether each unit is off the trend.
        reference: Output of ``outlier_reference``.
        separator: Line break of the figure library.

    Returns:
        The share of units off the trend and, when there are
        references, the share typical of them and their 95th
        percentile.
    """
    result = (f"{condition}: {100 * off.mean():.1f} % of {len(off)} "
              f"units off the trend")
    if reference is not None:
        result += (f"{separator}references: typical "
                   f"{100 * reference[0]:.1f} %, 95 % "
                   f"{100 * reference[1]:.1f} %")

    return result


def static_rho(result: QcResult, colours: dict[str, str],
               reference: tuple[float, float] | None) -> plt.Figure:
    """Figure 2, static: rho against depth per condition.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.
        reference: Output of ``outlier_reference``.

    Returns:
        The figure.
    """
    conditions = list(result.fits)
    fig, axes = plt.subplots(1, len(conditions), sharey=True,
                             figsize=(FIG_WIDTH, PANEL_HEIGHT),
                             squeeze=False)
    for ax, condition in zip(axes[0], conditions, strict=True):
        table = rho_data(result, condition)
        low, high = rho_limits(table)
        clipped = table["rho"].clip(lower=low, upper=high)
        ax.hexbin(np.log10(table["depth"]), clipped, gridsize=45,
                  bins="log", cmap="Greys", mincnt=1, linewidths=0)
        off = table["off_trend"].to_numpy()
        ax.scatter(np.log10(table["depth"][off]), clipped[off], s=3,
                   color=colours[condition], label="off the trend",
                   linewidths=0)
        order = np.argsort(table["depth"].to_numpy())
        ax.plot(np.log10(table["depth"].to_numpy()[order]),
                table["trend"].to_numpy()[order], color=INK, lw=1.5,
                label="trend")
        ax.set_title(rho_title(condition, off, reference, "\n"))
        ax.set_xlabel("log10 mean gene total")
        ax.legend(fontsize=7, loc="upper right")
    axes[0, 0].set_ylabel("rho (overdispersion of the usage)")
    fig.tight_layout()
    result_fig = fig

    return result_fig


def interactive_rho(result: QcResult, colours: dict[str, str],
                    reference: tuple[float, float] | None) -> go.Figure:
    """Figure 2, interactive: rho against depth per condition.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.
        reference: Output of ``outlier_reference``.

    Returns:
        The figure (hover shows the transcript).
    """
    conditions = list(result.fits)
    titles = []
    for condition in conditions:
        off = rho_data(result, condition)["off_trend"].to_numpy()
        titles.append(rho_title(condition, off, reference, "<br>"))
    fig = make_subplots(rows=1, cols=len(conditions), shared_yaxes=True,
                        subplot_titles=titles, horizontal_spacing=0.04)
    for col, condition in enumerate(conditions, start=1):
        table = rho_data(result, condition)
        low, high = rho_limits(table)
        shown = sample_units(table)
        for off, colour, name in ((False, MUTED, "units on the trend"),
                                  (True, colours[condition],
                                   f"{condition}: off the trend")):
            part = shown[shown["off_trend"] == off]
            fig.add_trace(go.Scattergl(
                x=part["depth"], y=part["rho"],
                mode="markers", name=name, text=part["transcript"],
                marker={"size": 4, "color": colour,
                        "opacity": 0.35 if not off else 0.7},
                hovertemplate="%{text}<br>depth %{x:.0f}<br>rho %{y:.3f}"
                              "<extra></extra>",
                showlegend=off or col == 1), row=1, col=col)
        trend = table.sort_values("depth")
        step = max(1, len(trend) // TREND_POINTS)
        trend = trend.iloc[::step]
        fig.add_trace(go.Scatter(
            x=trend["depth"], y=trend["trend"], mode="lines",
            line={"color": INK, "width": 2}, name="trend",
            hoverinfo="skip", showlegend=col == 1), row=1, col=col)
        fig.update_xaxes(type="log", title_text="mean gene total",
                         row=1, col=col)
        # The axis, not the data, is clipped: zooming out shows the
        # extreme units.
        fig.update_yaxes(range=[low, high], row=1, col=col)
    fig = styled(fig, 460)
    fig.update_yaxes(title_text="rho (overdispersion of the usage)",
                     row=1, col=1)
    fig.update_layout(legend={"y": 1.12})
    result_fig = fig

    return result_fig


def static_samples(samples: pd.DataFrame, colours: dict[str, str]
                   ) -> plt.Figure:
    """Figure 3, static: RLE of the residuals and sample variance.

    Args:
        samples: Per-sample table of the QC.
        colours: Output of ``condition_colours``.

    Returns:
        The figure.
    """
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(FIG_WIDTH, PANEL_HEIGHT + 0.6),
        gridspec_kw={"width_ratios": [2, 1]})
    stats_rows = [{"label": s, "whislo": r["rle_q5"], "q1": r["rle_q25"],
                   "med": r["rle_q50"], "q3": r["rle_q75"],
                   "whishi": r["rle_q95"], "fliers": []}
                  for s, r in samples.iterrows()]
    boxes = left.bxp(stats_rows, showfliers=False, patch_artist=True,
                     medianprops={"color": INK},
                     whiskerprops={"color": MUTED},
                     capprops={"color": MUTED})
    for patch, condition in zip(boxes["boxes"], samples["condition"],
                                strict=True):
        patch.set_facecolor(colours[condition])
        patch.set_edgecolor("white")
    for tick, outlier in zip(left.get_xticklabels(), samples["outlier"],
                             strict=True):
        if outlier:
            tick.set_color(FLAG_COLOURS["red"])
            tick.set_fontweight("bold")
    left.axhline(0, color=INK_2, lw=0.6)
    left.set_ylabel("RLE of the residuals")
    left.tick_params(axis="x", rotation=90, labelsize=6)
    for condition in dict.fromkeys(samples["condition"]):
        part = samples[samples["condition"] == condition]
        right.scatter(part["total"], part["variance"], s=26,
                      color=colours[condition], edgecolor="white",
                      label=condition)
    flagged = samples[samples["outlier"]]
    right.scatter(flagged["total"], flagged["variance"], s=70,
                  facecolor="none", edgecolor=FLAG_COLOURS["red"],
                  linewidth=1.5, label="outlier")
    right.axhline(samples["fence"].iloc[0], color=FLAG_COLOURS["red"],
                  ls="--", lw=1)
    for name, row in flagged.iterrows():
        right.annotate(name, (row["total"], row["variance"]), fontsize=7,
                       color=INK, xytext=(4, 4),
                       textcoords="offset points")
    right.set_xscale("log")
    # Library sizes often span less than a decade, so the ticks are
    # put at 1, 2 and 5 of every decade.
    right.xaxis.set_major_locator(matplotlib.ticker.LogLocator(
        subs=(1.0, 2.0, 5.0)))
    right.xaxis.set_major_formatter(matplotlib.ticker.EngFormatter())
    right.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    right.set_xlabel("library size")
    right.set_ylabel("residual variance")
    right.legend(fontsize=7)
    fig.tight_layout()
    result = fig

    return result


def interactive_samples(samples: pd.DataFrame, colours: dict[str, str]
                        ) -> go.Figure:
    """Figure 3, interactive: RLE of the residuals and sample variance.

    Args:
        samples: Per-sample table of the QC.
        colours: Output of ``condition_colours``.

    Returns:
        The figure.
    """
    fig = make_subplots(rows=1, cols=2, column_widths=[0.62, 0.38],
                        horizontal_spacing=0.08,
                        subplot_titles=["Residuals of each sample",
                                        "Residual variance against "
                                        "library size"])
    for condition in dict.fromkeys(samples["condition"]):
        part = samples[samples["condition"] == condition]
        fig.add_trace(go.Box(
            x=part.index, q1=part["rle_q25"], median=part["rle_q50"],
            q3=part["rle_q75"], lowerfence=part["rle_q5"],
            upperfence=part["rle_q95"], name=condition,
            marker_color=colours[condition], line={"width": 1.5},
            legendgroup=condition), row=1, col=1)
        fig.add_trace(go.Scatter(
            x=part["total"], y=part["variance"], mode="markers",
            text=part.index, name=condition, legendgroup=condition,
            showlegend=False,
            marker={"color": colours[condition], "size": 11,
                    "line": {"color": "white", "width": 1.5}},
            hovertemplate="%{text}<br>library %{x:.3s}<br>variance "
                          "%{y:.2f}<extra></extra>"), row=1, col=2)
    flagged = samples[samples["outlier"]]
    fig.add_trace(go.Scatter(
        x=flagged["total"], y=flagged["variance"], mode="markers+text",
        text=flagged.index, textposition="top center", name="outlier",
        textfont={"color": INK},
        marker={"size": 20, "color": "rgba(0,0,0,0)",
                "line": {"color": FLAG_COLOURS["red"], "width": 2}},
        hoverinfo="skip"), row=1, col=2)
    fig.add_hline(y=samples["fence"].iloc[0], line_dash="dash",
                  line_color=FLAG_COLOURS["red"], line_width=1,
                  annotation_text="fence", annotation_font_color=INK_2,
                  row=1, col=2)
    fig = styled(fig, 440)
    fig.update_xaxes(type="log", title_text="library size", row=1, col=2)
    fig.update_yaxes(title_text="RLE", row=1, col=1)
    fig.update_yaxes(title_text="residual variance", row=1, col=2)
    fig.update_layout(legend={"y": 1.1})
    result = fig

    return result


def pca_levels(result: QcResult, condition: str) -> tuple[list[str], str]:
    """Levels that mark the samples in the PCA of one condition.

    Args:
        result: Result of the QC.
        condition: Condition.

    Returns:
        Level of every sample for the first covariate that varies
        within the condition and has fewer levels than samples, and
        the name of the covariate ("" when there is none).
    """
    samples = result.fits[condition].units.samples
    labels, name = ["" for _ in samples], ""
    for column in result.covariates.columns:
        values = result.covariates.loc[samples, column].astype(str)
        if not name and 1 < values.nunique() < len(samples):
            labels, name = values.to_list(), column
    output = (labels, name)

    return output


def structure_reference(references: pd.DataFrame, reads: str
                        ) -> tuple[float, float] | None:
    """Strength of the first component typical of the references.

    Args:
        references: Reference values of the package.
        reads: ``short`` or ``long``.

    Returns:
        Median and 95th percentile of ``pc1_excess`` (share of the
        first component over its mean after permuting) among the
        reference partitions of the technology, or None.
    """
    result = metric_quantiles(references, "pc1_excess", reads,
                              (0.5, 0.95))

    return result


def structure_marks(pca: dict, reference: tuple[float, float] | None
                    ) -> list[tuple[float, str, str]]:
    """Share of the first component at the levels of the references.

    Args:
        pca: PCA of one condition (``structure.pca``).
        reference: Output of ``structure_reference``.

    Returns:
        (share, line style, label) for the typical level and the 95th
        percentile of the references; empty without references.
    """
    result = []
    if reference is not None:
        base = float(np.mean(pca["null"][:, 0]))
        result = [(level * base, style, label) for level, style, label
                  in zip(reference, ("solid", "dot"),
                         ("PC1 in the references, typical",
                          "PC1 in the references, 95 %"), strict=True)]

    return result


def structure_title(condition: str, pca: dict,
                    reference: tuple[float, float] | None,
                    separator: str) -> str:
    """Title of a parallel-analysis panel.

    Args:
        condition: Condition of the panel.
        pca: PCA of one condition (``structure.pca``).
        reference: Output of ``structure_reference``.
        separator: Line break of the figure library.

    Returns:
        Strength of the first component over the permuted data and,
        when there are references, its typical level and 95th
        percentile among them.
    """
    result = (f"{condition}: PC1 {pca['pc1_excess']:.2f} x the "
              f"permuted, {pca['n_pcs']} component(s) above")
    if reference is not None:
        result += (f"{separator}references: typical "
                   f"{reference[0]:.2f} x, 95 % {reference[1]:.2f} x")

    return result


def static_structure(result: QcResult, colours: dict[str, str],
                     reference: tuple[float, float] | None
                     ) -> plt.Figure:
    """Figure 4, static: PCA of the residuals and parallel analysis.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.
        reference: Output of ``structure_reference``.

    Returns:
        The figure.
    """
    conditions = [c for c, p in result.pcas.items() if p is not None]
    n = max(len(conditions), 1)
    fig, axes = plt.subplots(n, 2, figsize=(FIG_WIDTH, PANEL_HEIGHT * n),
                             squeeze=False)
    for (left, right), condition in zip(axes, conditions, strict=False):
        pca = result.pcas[condition]
        labels, name = pca_levels(result, condition)
        for i, level in enumerate(dict.fromkeys(labels)):
            member = np.array(labels) == level
            left.scatter(pca["scores"][member, 0],
                         pca["scores"][member, 1], s=40,
                         marker=MPL_SYMBOLS[i % len(MPL_SYMBOLS)],
                         color=colours[condition], edgecolor="white",
                         label=f"{name} = {level}" if name else None)
        for sample, x, y in zip(result.fits[condition].units.samples,
                                pca["scores"][:, 0], pca["scores"][:, 1],
                                strict=True):
            left.annotate(sample, (x, y), fontsize=6, color=INK_2,
                          xytext=(3, 3), textcoords="offset points")
        if name:
            left.legend(fontsize=7)
        left.set_title(f"{condition}: residuals on PC1 and PC2")
        left.set_xlabel("PC1")
        left.set_ylabel("PC2")
        k = np.arange(1, len(pca["shares"]) + 1)
        right.plot(k, pca["shares"], "o-", color=colours[condition],
                   label="observed")
        right.plot(k, np.quantile(pca["null"], 0.95, axis=0), "--",
                   color=MUTED, label="permuted, 95 %")
        for share, style, label in structure_marks(pca, reference):
            right.plot([0.7, 1.3], [share, share], color=INK, lw=1.4,
                       ls=":" if style == "dot" else "-", label=label)
        right.set_title(structure_title(condition, pca, reference, "\n"),
                        fontsize=9)
        right.set_xlabel("component")
        right.set_ylabel("share of the residual variance")
        right.legend(fontsize=7)
    fig.tight_layout()
    result_fig = fig

    return result_fig


def interactive_structure(result: QcResult, colours: dict[str, str],
                          reference: tuple[float, float] | None
                          ) -> go.Figure:
    """Figure 4, interactive: PCA of the residuals and parallel analysis.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.
        reference: Output of ``structure_reference``.

    Returns:
        The figure.
    """
    conditions = [c for c, p in result.pcas.items() if p is not None]
    n = max(len(conditions), 1)
    titles = []
    for condition in conditions:
        titles += [f"{condition}: residuals on PC1 and PC2",
                   structure_title(condition, result.pcas[condition],
                                   reference, "<br>")]
    fig = make_subplots(rows=n, cols=2, subplot_titles=titles or None,
                        vertical_spacing=0.3 / n)
    for i, condition in enumerate(conditions, start=1):
        pca = result.pcas[condition]
        labels, name = pca_levels(result, condition)
        samples = np.array(result.fits[condition].units.samples)
        for j, level in enumerate(dict.fromkeys(labels)):
            member = np.array(labels) == level
            fig.add_trace(go.Scatter(
                x=pca["scores"][member, 0], y=pca["scores"][member, 1],
                mode="markers+text", text=samples[member],
                textposition="top center", textfont={"size": 10,
                                                     "color": INK_2},
                name=f"{condition}: {name} = {level}" if name
                else condition, showlegend=bool(name),
                marker={"size": 11, "color": colours[condition],
                        "symbol": PLOTLY_SYMBOLS[j % len(PLOTLY_SYMBOLS)],
                        "line": {"color": "white", "width": 1.5}},
                hovertemplate="%{text}<extra></extra>"), row=i, col=1)
        k = np.arange(1, len(pca["shares"]) + 1)
        fig.add_trace(go.Scatter(
            x=k, y=pca["shares"], mode="lines+markers",
            line={"color": colours[condition], "width": 2},
            name="observed", showlegend=False), row=i, col=2)
        fig.add_trace(go.Scatter(
            x=k, y=np.quantile(pca["null"], 0.95, axis=0), mode="lines",
            line={"color": MUTED, "dash": "dash"},
            name="permuted, 95 %", showlegend=i == 1), row=i, col=2)
        for share, style, label in structure_marks(pca, reference):
            fig.add_trace(go.Scatter(
                x=[0.7, 1.3], y=[share, share], mode="lines",
                line={"color": INK, "dash": style, "width": 2},
                name=label, showlegend=i == 1,
                hovertemplate=f"{label}: %{{y:.3f}}<extra></extra>"),
                row=i, col=2)
    fig.update_xaxes(title_text="component", row=n, col=2)
    fig = styled(fig, 400 * n)
    result_fig = fig

    return result_fig


def metric_quantiles(references: pd.DataFrame, metric: str, reads: str,
                     levels: tuple[float, ...]) -> tuple[float, ...] | None:
    """Quantiles of a metric among the reference partitions.

    Args:
        references: Reference values of the package.
        metric: Name of the metric.
        reads: ``short`` or ``long``.
        levels: Quantile levels in [0, 1].

    Returns:
        One quantile per level among the reference partitions of the
        technology, or None when there are none.
    """
    values = references.loc[(references["metric"] == metric)
                            & (references["reads"] == reads),
                            "value"].dropna()
    result = (tuple(float(values.quantile(level)) for level in levels)
              if len(values) else None)

    return result


def saturation_reference(references: pd.DataFrame, reads: str
                         ) -> tuple[float, float, float] | None:
    """Saturation with 75 % of the reads typical of the references.

    Args:
        references: Reference values of the package.
        reads: ``short`` or ``long``.

    Returns:
        5th percentile, median and 95th percentile of
        ``saturation_75`` among the reference partitions of the
        technology, or None.
    """
    result = metric_quantiles(references, "saturation_75", reads,
                              (0.05, 0.5, 0.95))

    return result


def saturation_curves(curve: pd.DataFrame
                      ) -> list[tuple[str, str, pd.Series, pd.Series]]:
    """Saturation curves as a percentage of the units with all reads.

    Args:
        curve: Saturation table.

    Returns:
        Label, colour, x (% of the reads) and y (% of the units with
        all the reads) of the DRIMSeq and the mean >= 1 curves.
    """
    result = []
    for column, name, colour in (("universe_dm", "DRIMSeq filter", INK),
                                 ("universe_mean1", "mean >= 1", MUTED)):
        full = curve[column].iloc[-1]
        share = 100 * curve[column] / full if full > 0 else curve[column]
        label = f"{name} ({full / 1000:.1f} k units)"
        result.append((label, colour, curve["fraction"] * 100, share))

    return result


def static_saturation(curve: pd.DataFrame,
                      reference: tuple[float, float, float] | None
                      ) -> plt.Figure:
    """Figure 5, static: testable units against the share of reads.

    Args:
        curve: Saturation table.
        reference: Output of ``saturation_reference``.

    Returns:
        The figure.
    """
    fig, ax = plt.subplots(figsize=(FIG_WIDTH / 2, PANEL_HEIGHT))
    ax.axhline(100, color=MUTED, ls="--", lw=1)
    if reference is not None:
        low, typical, high = (100 * value for value in reference)
        ax.plot([75, 75], [low, high], color=AXIS, lw=9,
                solid_capstyle="butt", zorder=1,
                label="references, 5-95 %")
        ax.plot([72, 78], [typical, typical], color=INK_2, lw=1.4,
                zorder=2, label="references, typical")
    for label, colour, x, y in saturation_curves(curve):
        ax.plot(x, y, "o-", color=colour, lw=1.5, ms=4, label=label,
                zorder=3)
    ax.set_xlabel("% of the reads")
    ax.set_ylabel("% of the testable units with all reads")
    ax.set_ylim(0, 110)
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    result = fig

    return result


def interactive_saturation(curve: pd.DataFrame,
                           reference: tuple[float, float, float] | None
                           ) -> go.Figure:
    """Figure 5, interactive: testable units against the share of reads.

    Args:
        curve: Saturation table.
        reference: Output of ``saturation_reference``.

    Returns:
        The figure.
    """
    fig = go.Figure()
    fig.add_hline(y=100, line_dash="dash", line_color=MUTED, line_width=1)
    if reference is not None:
        low, typical, high = (100 * value for value in reference)
        fig.add_trace(go.Scatter(
            x=[75, 75], y=[low, high], mode="lines",
            name="references, 5-95 %", hoverinfo="skip",
            line={"color": AXIS, "width": 12}))
        fig.add_trace(go.Scatter(
            x=[72, 78], y=[typical, typical], mode="lines",
            name="references, typical", hoverinfo="skip",
            line={"color": INK_2, "width": 2}))
    for label, colour, x, y in saturation_curves(curve):
        fig.add_trace(go.Scatter(
            x=x, y=y, mode="lines+markers", name=label,
            line={"color": colour, "width": 2},
            hovertemplate="%{x:.0f} % of the reads: %{y:.0f} % of the "
                          "units<extra></extra>"))
    fig = styled(fig, 340)
    fig.update_xaxes(title_text="% of the reads")
    fig.update_yaxes(title_text="% of the testable units with all reads",
                     range=[0, 110])
    fig.update_layout(showlegend=True)
    result = fig

    return result


def null_histogram(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Density histogram of p-values on [0, 1].

    Args:
        values: P-values.

    Returns:
        Bin centres and densities.
    """
    density, edges = np.histogram(values, bins=P_BINS, range=(0, 1),
                                  density=True)
    result = ((edges[:-1] + edges[1:]) / 2, density)

    return result


def null_reference(references: pd.DataFrame, reads: str
                   ) -> tuple[float, float] | None:
    """Level of the first p-value bin typical of the references.

    The first bin of a density histogram with ``P_BINS`` bins is the
    share of p < 0.05 over 0.05, which is ``null_excess``.

    Args:
        references: Reference values of the package.
        reads: ``short`` or ``long``.

    Returns:
        Median and 95th percentile of ``null_excess`` among the
        reference partitions of the technology, or None.
    """
    result = metric_quantiles(references, "null_excess", reads,
                              (0.5, 0.95))

    return result


def static_null(null_p: dict[str, np.ndarray | None],
                colours: dict[str, str],
                reference: tuple[float, float] | None) -> plt.Figure:
    """Figure 6, static: p-values of the null splits per condition.

    Args:
        null_p: Pooled p-values of every condition (None if skipped).
        colours: Output of ``condition_colours``.
        reference: Output of ``null_reference``.

    Returns:
        The figure.
    """
    conditions = list(null_p)
    fig, axes = plt.subplots(1, len(conditions), sharey=True,
                             figsize=(FIG_WIDTH, PANEL_HEIGHT),
                             squeeze=False)
    for ax, condition in zip(axes[0], conditions, strict=True):
        values = null_p[condition]
        if values is None:
            ax.text(0.5, 0.5, "too few replicates", ha="center",
                    va="center", transform=ax.transAxes, color=INK_2)
        else:
            centres, density = null_histogram(values)
            ax.bar(centres, density, width=0.9 / P_BINS,
                   color=colours[condition])
            ax.axhline(1, color=INK, ls="--", lw=1)
            ax.set_ylim(0, 1.15 * max([density.max()]
                                      + list(reference or [])))
            ax.annotate("calibrated", (1, 1), xytext=(0, 4),
                        textcoords="offset points", ha="right",
                        fontsize=7, color=INK_2)
            if reference is not None:
                for level, style, label in zip(
                        reference, ("-", ":"),
                        ("typical of the references",
                         "95 % of the references"), strict=True):
                    ax.plot([0, 2 * FIRST_BIN], [level, level], ls=style,
                            color=INK, lw=1.4)
                    ax.annotate(label, (2 * FIRST_BIN, level),
                                xytext=(4, 0), textcoords="offset points",
                                va="center", fontsize=7, color=INK_2)
        ax.set_title(condition)
        ax.set_xlabel("p-value of the null splits")
    axes[0, 0].set_ylabel("density")
    fig.tight_layout()
    result = fig

    return result


def interactive_null(null_p: dict[str, np.ndarray | None],
                     colours: dict[str, str],
                     reference: tuple[float, float] | None
                     ) -> go.Figure:
    """Figure 6, interactive: p-values of the null splits.

    Args:
        null_p: Pooled p-values of every condition (None if skipped).
        colours: Output of ``condition_colours``.
        reference: Output of ``null_reference``.

    Returns:
        The figure.
    """
    conditions = list(null_p)
    fig = make_subplots(rows=1, cols=len(conditions), shared_yaxes=True,
                        subplot_titles=conditions,
                        horizontal_spacing=0.04)
    for col, condition in enumerate(conditions, start=1):
        values = null_p[condition]
        if values is not None:
            centres, density = null_histogram(values)
            fig.add_trace(go.Bar(
                x=centres, y=density, width=0.9 / P_BINS,
                marker_color=colours[condition], showlegend=False,
                hovertemplate="p %{x:.3f}<br>density %{y:.2f}"
                              "<extra></extra>"), row=1, col=col)
            if reference is not None:
                for level, dash, label in zip(
                        reference, ("solid", "dot"),
                        ("typical of the references",
                         "95 % of the references"), strict=True):
                    fig.add_trace(go.Scatter(
                        x=[0, 2 * FIRST_BIN], y=[level, level],
                        mode="lines+text", text=["", label],
                        textposition="middle right",
                        textfont={"color": INK_2, "size": 11},
                        line={"color": INK, "dash": dash, "width": 2},
                        showlegend=False,
                        hovertemplate=f"{label}: %{{y:.2f}}"
                                      f"<extra></extra>"),
                        row=1, col=col)
        fig.add_hline(y=1, line_dash="dash", line_color=INK,
                      line_width=1, annotation_text="calibrated",
                      annotation_font_color=INK_2, row=1, col=col)
        fig.update_xaxes(title_text="p-value of the null splits",
                         range=[0, 1], row=1, col=col)
    fig = styled(fig, 360)
    fig.update_yaxes(title_text="density", row=1, col=1)
    if reference is not None:
        tallest = max([reference[1]] + [null_histogram(v)[1].max()
                                        for v in null_p.values()
                                        if v is not None])
        fig.update_yaxes(range=[0, 1.15 * tallest])
    result = fig

    return result


def metric_value(features: pd.DataFrame, metric: str,
                 scope: str) -> float | None:
    """Value of one metric in one scope.

    Args:
        features: Flagged rows of the QC.
        metric: Name of the metric.
        scope: Scope of the row.

    Returns:
        The value, or None when the row is missing or not computed.
    """
    match = features[(features["metric"] == metric)
                     & (features["scope"] == scope)]["value"].dropna()
    result = float(match.iloc[0]) if len(match) else None

    return result


def no_data(ax: plt.Axes, text: str) -> None:
    """Write a short note in an empty static panel.

    Args:
        ax: Axes.
        text: Note.
    """
    ax.text(0.5, 0.5, text, ha="center", va="center",
            transform=ax.transAxes, color=INK_2)
    ax.set_xticks([])
    ax.set_yticks([])


def level_greys(n_levels: int) -> list[str]:
    """Grey shades for the levels of a covariate.

    The levels are not conditions, so they get greys, never the
    categorical colours.

    Args:
        n_levels: Number of levels.

    Returns:
        Hex colours from light to dark.
    """
    light = np.array(matplotlib.colors.to_rgb(LEVEL_LIGHT))
    dark = np.array(matplotlib.colors.to_rgb(INK_2))
    steps = np.linspace(0, 1, max(n_levels, 2))[:n_levels]
    result = [matplotlib.colors.to_hex(light + (dark - light) * k)
              for k in steps]

    return result


def design_covariates(result: QcResult) -> list[str]:
    """Covariates drawn against the condition.

    Args:
        result: Result of the QC.

    Returns:
        Up to ``MAX_COVARIATE_PANELS`` covariates with more than one
        level and fewer levels than samples.
    """
    n_samples = len(result.covariates)
    chosen = [c for c in result.covariates.columns
              if 1 < result.covariates[c].astype(str).nunique()
              < n_samples]
    result_list = chosen[:MAX_COVARIATE_PANELS]

    return result_list


def jitter(n_points: int) -> np.ndarray:
    """Fixed horizontal offsets of the points of a strip.

    Args:
        n_points: Number of points.

    Returns:
        Offsets that cycle through -0.1, 0 and 0.1, so the points do
        not draw a slope; the same for every run.
    """
    result = ((np.arange(n_points) % 3) - 1) * 0.1

    return result


def static_design(result: QcResult, colours: dict[str, str]
                  ) -> plt.Figure:
    """Design, static: library size and covariates per condition.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.

    Returns:
        The figure.
    """
    samples = result.samples
    conditions = list(dict.fromkeys(samples["condition"]))
    covariates = design_covariates(result)
    fig, axes = plt.subplots(
        1, 1 + len(covariates), figsize=(FIG_WIDTH, PANEL_HEIGHT),
        squeeze=False)
    library = axes[0, 0]
    for i, condition in enumerate(conditions):
        sizes = np.sort(samples.loc[samples["condition"] == condition,
                                    "total"].to_numpy()) / 1e6
        library.scatter(i + jitter(len(sizes)), sizes, s=30,
                        color=colours[condition], edgecolor="white")
    library.set_xticks(range(len(conditions)), conditions)
    library.set_xlim(-0.6, len(conditions) - 0.4)
    library.set_ylim(bottom=0)
    library.set_ylabel("library size (million reads)")
    effect = metric_value(result.features, "depth_confounding",
                          "contrast")
    library.set_title("library size" + (f": |r| = {effect:.2f}"
                                         if effect is not None else ""))
    for ax, covariate in zip(axes[0, 1:], covariates, strict=True):
        table = pd.crosstab(result.covariates[covariate].astype(str),
                            samples["condition"]).reindex(
            columns=conditions, fill_value=0)
        bottom = np.zeros(len(conditions))
        for (level, counts), colour in zip(
                table.iterrows(), level_greys(len(table)), strict=True):
            ax.bar(conditions, counts.to_numpy(), bottom=bottom,
                   color=colour, width=0.55, edgecolor="white",
                   label=level)
            bottom += counts.to_numpy()
        value = metric_value(result.features, f"cramer_v:{covariate}",
                             "dataset")
        ax.set_title(f"{covariate}" + (f": Cramér's V = {value:.2f}"
                                       if value is not None else ""))
        ax.set_ylabel("samples")
        ax.set_ylim(0, bottom.max() * 1.3)
        ax.legend(fontsize=6, ncol=min(4, len(table)), loc="upper center")
    fig.tight_layout()
    output = fig

    return output


def interactive_design(result: QcResult, colours: dict[str, str]
                       ) -> go.Figure:
    """Design, interactive: library size and covariates per condition.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.

    Returns:
        The figure.
    """
    samples = result.samples
    conditions = list(dict.fromkeys(samples["condition"]))
    covariates = design_covariates(result)
    effect = metric_value(result.features, "depth_confounding",
                          "contrast")
    titles = ["Library size" + (f": |r| = {effect:.2f}"
                                if effect is not None else "")]
    for covariate in covariates:
        value = metric_value(result.features, f"cramer_v:{covariate}",
                             "dataset")
        titles.append(covariate + (f": Cramér's V = {value:.2f}"
                                   if value is not None else ""))
    fig = make_subplots(rows=1, cols=len(titles), subplot_titles=titles,
                        horizontal_spacing=0.08)
    for i, condition in enumerate(conditions):
        part = samples[samples["condition"] == condition].sort_values(
            "total")
        fig.add_trace(go.Scatter(
            x=i + jitter(len(part)), y=part["total"] / 1e6,
            mode="markers", text=part.index, name=condition,
            showlegend=False,
            marker={"color": colours[condition], "size": 11,
                    "line": {"color": "white", "width": 1.5}},
            hovertemplate="%{text}<br>%{y:.2f} M reads<extra></extra>"),
            row=1, col=1)
    fig.update_xaxes(tickvals=list(range(len(conditions))),
                     ticktext=conditions, range=[-0.6, len(conditions)
                                                 - 0.4], row=1, col=1)
    fig.update_yaxes(title_text="library size (million reads)",
                     rangemode="tozero", row=1, col=1)
    for col, covariate in enumerate(covariates, start=2):
        table = pd.crosstab(result.covariates[covariate].astype(str),
                            samples["condition"]).reindex(
            columns=conditions, fill_value=0)
        for (level, counts), colour in zip(
                table.iterrows(), level_greys(len(table)), strict=True):
            fig.add_trace(go.Bar(
                x=conditions, y=counts.to_numpy(), name=str(level),
                marker_color=colour, showlegend=False,
                hovertemplate=f"{covariate} = {level}<br>%{{x}}: %{{y}} "
                              f"samples<extra></extra>"),
                row=1, col=col)
        fig.update_yaxes(title_text="samples", row=1, col=col)
    fig = styled(fig, 360)
    fig.update_layout(barmode="stack")
    result_fig = fig

    return result_fig


def positive_log_rho(fit_rho: np.ndarray) -> np.ndarray:
    """log10 of the positive rho of a condition.

    Moment estimates can be zero or negative; they have no logarithm
    and are left out of the histogram.

    Args:
        fit_rho: Moment rho of every unit.

    Returns:
        log10 rho of the units with rho > 0 inside the bins; clipping
        would pile the tiny estimates into the first bin.
    """
    values = np.log10(fit_rho[fit_rho > 0])
    result = values[(values >= RHO_BINS[0]) & (values <= RHO_BINS[-1])]

    return result


def ratio_title(result: QcResult) -> str:
    """Title of the variance-ratio figure.

    Args:
        result: Result of the QC.

    Returns:
        The title, with the ratio when there is a contrast.
    """
    ratio = metric_value(result.features, "rho_ratio", "contrast")
    result_title = ("Distribution of rho per condition"
                    + (f": ratio of the 90th percentiles = {ratio:.2f}"
                       if ratio is not None else ""))

    return result_title


def static_ratio(result: QcResult, colours: dict[str, str]
                 ) -> plt.Figure:
    """Variance, static: distribution of rho in every condition.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.

    Returns:
        The figure.
    """
    fig, ax = plt.subplots(figsize=(FIG_WIDTH * 0.6, PANEL_HEIGHT))
    for condition, fit in result.fits.items():
        ax.hist(positive_log_rho(fit.rho), bins=RHO_BINS,
                color=colours[condition], histtype="step", lw=1.8,
                label=condition)
    ax.set_xlabel("log10 rho (left: replicates agree; right: they "
                  "disagree)")
    ax.set_ylabel("units")
    ax.set_title(ratio_title(result))
    ax.legend(fontsize=7)
    fig.tight_layout()
    output = fig

    return output


def interactive_ratio(result: QcResult, colours: dict[str, str]
                      ) -> go.Figure:
    """Variance, interactive: distribution of rho in every condition.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.

    Returns:
        The figure.
    """
    fig = go.Figure()
    centres = (RHO_BINS[:-1] + RHO_BINS[1:]) / 2
    for condition, fit in result.fits.items():
        counts, _ = np.histogram(positive_log_rho(fit.rho), bins=RHO_BINS)
        fig.add_trace(go.Scatter(
            x=centres, y=counts, mode="lines", name=condition,
            line={"color": colours[condition], "width": 2.5,
                  "shape": "hvh"},
            hovertemplate="rho ~ 10^%{x:.2f}<br>%{y} units"
                          "<extra>" + condition + "</extra>"))
    fig = styled(fig, 340)
    fig.update_layout(title={"text": ratio_title(result),
                             "font": {"size": 13, "color": INK}},
                      margin={"t": 70})
    fig.update_xaxes(title_text="log10 rho (left: replicates agree; "
                                "right: they disagree)")
    fig.update_yaxes(title_text="units", rangemode="tozero")
    result_fig = fig

    return result_fig


def genetic_examples(fit: GroupFit) -> dict:
    """Units of one condition whose replicates split into clusters.

    Args:
        fit: Variance fit of the condition.

    Returns:
        ``tested`` (False when the condition has too few samples),
        ``n_bimodal``, ``n_tested``, and ``usage`` and ``names`` of up
        to ``MAX_GENETIC_UNITS`` of the deepest bimodal units.
    """
    units = fit.units
    n_samples = units.y.shape[1]
    output = {"tested": n_samples >= 2 * cluster_size(n_samples),
              "n_bimodal": 0, "n_tested": 0,
              "usage": np.zeros((0, n_samples)), "names": []}
    if output["tested"]:
        tested, bimodal = bimodal_units(fit)
        index = np.flatnonzero(bimodal)
        depth = np.median(units.t[index], axis=1)
        chosen = index[np.argsort(-depth)[:MAX_GENETIC_UNITS]]
        output.update(n_bimodal=int(bimodal.sum()),
                      n_tested=int(tested.sum()),
                      usage=units.y[chosen] / units.t[chosen],
                      names=[str(t) for t in units.transcripts[chosen]])
    result = output

    return result


def genetic_title(condition: str, examples: dict) -> str:
    """Title of the panel of one condition in the genetic figure.

    Args:
        condition: Condition.
        examples: Output of ``genetic_examples``.

    Returns:
        The title.
    """
    share = examples["n_bimodal"] / max(examples["n_tested"], 1)
    result = (f"{condition}: {examples['n_bimodal']} of "
              f"{examples['n_tested']} units split ({share:.1%})"
              if examples["tested"] else f"{condition}: too few "
                                         f"replicates")

    return result


def static_genetic(result: QcResult, colours: dict[str, str]
                   ) -> plt.Figure:
    """Genetic effect, static: usage of units that split in clusters.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.

    Returns:
        The figure.
    """
    conditions = list(result.fits)
    fig, axes = plt.subplots(1, len(conditions), sharex=True,
                             figsize=(FIG_WIDTH, PANEL_HEIGHT + 0.4),
                             squeeze=False)
    for ax, condition in zip(axes[0], conditions, strict=True):
        examples = genetic_examples(result.fits[condition])
        ax.set_title(genetic_title(condition, examples))
        if len(examples["names"]) == 0:
            no_data(ax, "no unit splits into clusters")
        else:
            for row, usage in enumerate(examples["usage"]):
                ax.scatter(usage, np.full(len(usage), row), s=26,
                           color=colours[condition], edgecolor="white")
            ax.set_yticks(range(len(examples["names"])),
                          [n[:18] for n in examples["names"]],
                          fontsize=6)
            ax.set_ylim(-0.6, len(examples["names"]) - 0.4)
            ax.invert_yaxis()
            ax.set_xlim(-0.02, 1.02)
            ax.set_xlabel("usage in each replicate (deepest units)")
    fig.tight_layout()
    output = fig

    return output


def interactive_genetic(result: QcResult, colours: dict[str, str]
                        ) -> go.Figure:
    """Genetic effect, interactive: usage of units that split.

    Args:
        result: Result of the QC.
        colours: Output of ``condition_colours``.

    Returns:
        The figure.
    """
    conditions = list(result.fits)
    examples = {c: genetic_examples(result.fits[c]) for c in conditions}
    fig = make_subplots(rows=1, cols=len(conditions),
                        subplot_titles=[genetic_title(c, examples[c])
                                        for c in conditions],
                        horizontal_spacing=0.14)
    for col, condition in enumerate(conditions, start=1):
        found = examples[condition]
        samples = result.fits[condition].units.samples
        for name, usage in zip(found["names"], found["usage"],
                               strict=True):
            fig.add_trace(go.Scatter(
                x=usage, y=[name] * len(usage), mode="markers",
                text=samples, showlegend=False,
                marker={"color": colours[condition], "size": 10,
                        "line": {"color": "white", "width": 1.5}},
                hovertemplate="%{y}<br>%{text}: usage %{x:.2f}"
                              "<extra></extra>"), row=1, col=col)
        if len(found["names"]) == 0:
            fig.add_annotation(text="no unit splits into clusters",
                               showarrow=False, row=1, col=col,
                               x=0.5, y=0.5, font={"color": INK_2})
        fig.update_xaxes(range=[-0.02, 1.02], title_text="usage in each "
                         "replicate (deepest units)", row=1, col=col)
        fig.update_yaxes(autorange="reversed", row=1, col=col)
    fig = styled(fig, 360)
    result_fig = fig

    return result_fig


def tie_points(ties: dict) -> tuple[np.ndarray, np.ndarray]:
    """Counts of the tied example pairs, one point per sample.

    Args:
        ties: Output of ``quantifier.tie_stats``.

    Returns:
        Counts + 1 of the first and the second isoform.
    """
    first, second = ties.get("pairs", (np.zeros((0, 0)),
                                       np.zeros((0, 0))))
    result = (first.ravel() + 1, second.ravel() + 1)

    return result


def tie_bars(ties: dict) -> tuple[list[str], list[float], list[str]]:
    """Bars of the observed and the chance share of tied genes.

    Args:
        ties: Output of ``quantifier.tie_stats``.

    Returns:
        Labels, shares in percent and colours.
    """
    result = (["in your data", "expected by chance"],
              [100 * ties.get("observed", 0.0),
               100 * ties.get("expected", 0.0)], [INK, AXIS])

    return result


def tie_title(ties: dict) -> str:
    """Title of the bars of tied genes: fold over chance.

    Args:
        ties: Output of ``quantifier.tie_stats``.

    Returns:
        The share of genes tied and its fold over the chance rate.
    """
    observed = ties.get("observed", 0.0)
    expected = ties.get("expected", 0.0)
    fold = f"{observed / expected:.1f} x" if expected > 0 else "above"
    result = f"tied genes: {100 * observed:.1f} %, {fold} the chance rate"

    return result


def static_ties(ties: dict) -> plt.Figure:
    """Quantifier, static: counts of tied isoforms and their share.

    Args:
        ties: Output of ``quantifier.tie_stats``.

    Returns:
        The figure.
    """
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(FIG_WIDTH, PANEL_HEIGHT),
        gridspec_kw={"width_ratios": [3, 2]})
    first, second = tie_points(ties)
    if len(first) == 0:
        no_data(left, "no tied pair")
    else:
        equal = first == second
        left.scatter(first[~equal], second[~equal], s=6, color=AXIS,
                     linewidths=0, label="different counts")
        left.scatter(first[equal], second[equal], s=8, color=INK,
                     linewidths=0, label="same count (tie)")
        top = max(first.max(), second.max()) * 1.5
        left.plot([1, top], [1, top], ls="--", color=MUTED, lw=1)
        left.set_xscale("log")
        left.set_yscale("log")
        left.set_xlabel("count of isoform 1 + 1")
        left.set_ylabel("count of isoform 2 + 1")
        left.legend(fontsize=7, loc="upper left")
    left.set_title(f"{len(ties.get('pairs', [[]])[0])} tied pairs, every "
                   f"sample")
    labels, shares, bar_colours = tie_bars(ties)
    right.barh(labels, shares, color=bar_colours, height=0.5)
    if "expected" in ties:
        right.axvline(100 * tie_cut(ties), ls=":", color=INK, lw=1.4,
                      label="amber cut")
        right.legend(fontsize=7, loc="center right")
    right.invert_yaxis()
    right.set_xlabel("% of genes with two isoforms tied")
    right.set_title(tie_title(ties), fontsize=9)
    fig.tight_layout()
    result = fig

    return result


def interactive_ties(ties: dict) -> go.Figure:
    """Quantifier, interactive: counts of tied isoforms and their share.

    Args:
        ties: Output of ``quantifier.tie_stats``.

    Returns:
        The figure.
    """
    n_pairs = len(ties.get("pairs", [[]])[0])
    fig = make_subplots(rows=1, cols=2, column_widths=[0.6, 0.4],
                        horizontal_spacing=0.16,
                        subplot_titles=[f"{n_pairs} tied pairs, every "
                                        f"sample", tie_title(ties)])
    first, second = tie_points(ties)
    equal = first == second
    for mask, label, colour in ((~equal, "different counts", AXIS),
                                (equal, "same count (tie)", INK)):
        fig.add_trace(go.Scattergl(
            x=first[mask], y=second[mask], mode="markers", name=label,
            marker={"color": colour, "size": 5},
            hovertemplate="isoform 1: %{x}<br>isoform 2: %{y}"
                          "<extra></extra>"), row=1, col=1)
    if len(first):
        top = float(max(first.max(), second.max())) * 1.5
        fig.add_trace(go.Scatter(x=[1, top], y=[1, top], mode="lines",
                                 line={"color": MUTED, "dash": "dash",
                                       "width": 1},
                                 showlegend=False, hoverinfo="skip"),
                      row=1, col=1)
    labels, shares, bar_colours = tie_bars(ties)
    fig.add_trace(go.Bar(y=labels, x=shares, orientation="h",
                         marker_color=bar_colours, showlegend=False,
                         hovertemplate="%{y}: %{x:.1f} %<extra></extra>"),
                  row=1, col=2)
    if "expected" in ties:
        fig.add_vline(x=100 * tie_cut(ties), line={"color": INK,
                                                   "dash": "dot"},
                      annotation_text="amber cut", row=1, col=2)
    fig = styled(fig, 380)
    fig.update_xaxes(type="log", dtick=1, title_text="count of isoform "
                                                      "1 + 1",
                     row=1, col=1)
    fig.update_yaxes(type="log", dtick=1, title_text="count of isoform "
                                                      "2 + 1",
                     row=1, col=1)
    fig.update_layout(legend={"y": 1.14}, margin={"t": 70})
    fig.update_xaxes(title_text="% of genes with two isoforms tied",
                     row=1, col=2)
    fig.update_yaxes(autorange="reversed", row=1, col=2)
    result = fig

    return result


def density_curves(result: QcResult) -> dict:
    """Histogram of the z-scores of the contrast and its two nulls.

    Args:
        result: Result of the QC (with a contrast).

    Returns:
        ``centres`` and ``density`` of the histogram, ``grid``, the
        theoretical null N(0, 1) and the empirical null of the widest
        stratum on the grid, its ``sigma`` and the strata table.
    """
    z_values = result.density_z[np.abs(result.density_z) < Z_RANGE]
    density, edges = np.histogram(z_values, bins=Z_BINS,
                                  range=(-Z_RANGE, Z_RANGE), density=True)
    table = result.density_table
    widest = table.loc[table["sigma"].idxmax()]
    grid = np.linspace(-Z_RANGE, Z_RANGE, 400)
    theoretical = np.exp(-grid ** 2 / 2) / np.sqrt(2 * np.pi)
    standard = (grid - widest["mu"]) / widest["sigma"]
    empirical = (np.exp(-standard ** 2 / 2)
                 / (widest["sigma"] * np.sqrt(2 * np.pi)))
    output = {"centres": (edges[:-1] + edges[1:]) / 2,
              "density": density, "grid": grid,
              "theoretical": theoretical, "empirical": empirical,
              "sigma": float(widest["sigma"]), "table": table}

    return output


def stratum_depth(table: pd.DataFrame) -> np.ndarray:
    """Typical depth of every stratum (geometric mean of its range).

    Args:
        table: Strata table of the density module.

    Returns:
        Depth per stratum.
    """
    result = np.sqrt(table["depth_min"].clip(lower=1)
                     * table["depth_max"]).to_numpy()

    return result


def static_density(result: QcResult) -> plt.Figure:
    """Signal density, static: z-scores and width of the null.

    Args:
        result: Result of the QC.

    Returns:
        The figure.
    """
    fig, (left, right) = plt.subplots(1, 2,
                                      figsize=(FIG_WIDTH, PANEL_HEIGHT))
    if result.density_z is None or result.density_table is None:
        no_data(left, "needs two conditions or --contrast")
        no_data(right, "")
    else:
        curves = density_curves(result)
        left.bar(curves["centres"], curves["density"],
                 width=2 * Z_RANGE / Z_BINS, color=AXIS)
        left.plot(curves["grid"], curves["theoretical"], "--", color=INK,
                  lw=1, label="theoretical null N(0, 1)")
        left.plot(curves["grid"], curves["empirical"], color=INK_2, lw=1.8,
                  label="empirical null (widest stratum)")
        left.set_xlabel("z-score of the contrast")
        left.set_ylabel("density")
        left.set_title(f"widest null: sigma* = {curves['sigma']:.2f}")
        left.legend(fontsize=7, loc="upper right")
        table = curves["table"]
        depth = stratum_depth(table)
        right.plot(depth, table["sigma"], "o-", color=INK, ms=5)
        for x, y, pi0 in zip(depth, table["sigma"], table["pi0"],
                             strict=True):
            right.annotate(f"pi0 {pi0:.2f}", (x, y), xytext=(0, 6),
                           textcoords="offset points", ha="center",
                           fontsize=6, color=INK_2)
        right.axhline(1, color=MUTED, lw=1)
        right.axhline(DENSE_SIGMA, color=FLAG_COLOURS["red"], ls="--",
                      lw=1)
        right.annotate(f"dense-signal cut {DENSE_SIGMA} (with pi0 < "
                       f"{DENSE_PI0})", (depth.max(), DENSE_SIGMA),
                       xytext=(0, 4), textcoords="offset points",
                       ha="right", fontsize=7, color=INK_2)
        right.set_xscale("log")
        right.set_ylim(0.5, max(2.0, table["sigma"].max() * 1.15))
        right.set_xlabel("depth of the stratum (mean gene total)")
        right.set_ylabel("sigma* (width of the null)")
        right.set_title("width of the null per depth stratum")
    fig.tight_layout()
    output = fig

    return output


def interactive_density(result: QcResult) -> go.Figure:
    """Signal density, interactive: z-scores and width of the null.

    Args:
        result: Result of the QC.

    Returns:
        The figure.
    """
    if result.density_z is None or result.density_table is None:
        fig = go.Figure()
        fig.add_annotation(text="needs two conditions or --contrast",
                           showarrow=False, x=0.5, y=0.5, xref="paper",
                           yref="paper", font={"color": INK_2})
        fig = styled(fig, 200)
        fig.update_xaxes(visible=False)
        fig.update_yaxes(visible=False)
    else:
        curves = density_curves(result)
        table = curves["table"]
        fig = make_subplots(rows=1, cols=2, horizontal_spacing=0.1,
                            subplot_titles=[
                                f"Widest null: sigma* = "
                                f"{curves['sigma']:.2f}",
                                "Width of the null per depth stratum"])
        fig.add_trace(go.Bar(x=curves["centres"], y=curves["density"],
                             width=2 * Z_RANGE / Z_BINS,
                             marker_color=AXIS, name="z-scores",
                             hovertemplate="z %{x:.1f}<br>density "
                                           "%{y:.3f}<extra></extra>"),
                      row=1, col=1)
        for key, label, dash, colour in (
                ("theoretical", "theoretical null N(0, 1)", "dash", INK),
                ("empirical", "empirical null (widest stratum)", "solid",
                 INK_2)):
            fig.add_trace(go.Scatter(x=curves["grid"], y=curves[key],
                                     mode="lines", name=label,
                                     line={"color": colour, "dash": dash,
                                           "width": 2},
                                     hoverinfo="skip"), row=1, col=1)
        fig.add_trace(go.Scatter(
            x=stratum_depth(table), y=table["sigma"],
            mode="lines+markers", name="sigma* per stratum",
            customdata=np.column_stack([table["pi0"], table["units"]]),
            line={"color": INK}, showlegend=False,
            hovertemplate="depth %{x:.0f}<br>sigma* %{y:.2f}<br>pi0 "
                          "%{customdata[0]:.2f}<br>%{customdata[1]} "
                          "genes<extra></extra>"), row=1, col=2)
        fig.add_hline(y=DENSE_SIGMA, line_dash="dash",
                      line_color=FLAG_COLOURS["red"], line_width=1,
                      annotation_text=f"dense-signal cut {DENSE_SIGMA} "
                                      f"(with pi0 < {DENSE_PI0})",
                      annotation_font_color=INK_2, row=1, col=2)
        fig.add_hline(y=1, line_color=MUTED, line_width=1, row=1, col=2)
        fig = styled(fig, 380)
        fig.update_xaxes(title_text="z-score of the contrast", row=1,
                         col=1)
        fig.update_yaxes(title_text="density", row=1, col=1)
        fig.update_xaxes(type="log", title_text="depth of the stratum",
                         row=1, col=2)
        fig.update_yaxes(title_text="sigma* (width of the null)",
                         range=[0.5, max(2.0, table["sigma"].max()
                                         * 1.15)], row=1, col=2)
        fig.update_layout(legend={"y": 1.12})
    result_fig = fig

    return result_fig


def all_figures(result: QcResult,
                references: pd.DataFrame) -> dict[str, tuple]:
    """Static and interactive version of every figure.

    Args:
        result: Result of the QC.
        references: Reference values of the package.

    Returns:
        Figure key -> (matplotlib figure, plotly figure).
    """
    colours = condition_colours(list(result.fits))
    data = percentile_data(result.features)
    reference = null_reference(references, result.reads)
    saturation_ref = saturation_reference(references, result.reads)
    outlier_ref = outlier_reference(references, result.reads)
    structure_ref = structure_reference(references, result.reads)
    with plt.rc_context(STATIC_STYLE):
        figures = {
            "percentiles": (static_percentiles(data, colours),
                            interactive_percentiles(data, colours)),
            "rho_depth": (static_rho(result, colours, outlier_ref),
                          interactive_rho(result, colours, outlier_ref)),
            "samples": (static_samples(result.samples, colours),
                        interactive_samples(result.samples, colours)),
            "structure": (static_structure(result, colours,
                                           structure_ref),
                          interactive_structure(result, colours,
                                                structure_ref)),
            "saturation": (static_saturation(result.saturation,
                                             saturation_ref),
                           interactive_saturation(result.saturation,
                                                  saturation_ref)),
            "null_splits": (static_null(result.null_p, colours,
                                        reference),
                            interactive_null(result.null_p, colours,
                                             reference)),
            "design": (static_design(result, colours),
                       interactive_design(result, colours)),
            "rho_ratio": (static_ratio(result, colours),
                          interactive_ratio(result, colours)),
            "genetic": (static_genetic(result, colours),
                        interactive_genetic(result, colours)),
            "ties": (static_ties(result.ties),
                     interactive_ties(result.ties)),
            "density": (static_density(result),
                        interactive_density(result))}
    output = figures

    return output
