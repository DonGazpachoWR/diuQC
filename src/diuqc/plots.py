"""
plots.py

Figures of the diuqc report, in two renderers that share the data:
matplotlib for the static report (PNG files next to ``qc_report.md``)
and plotly for the interactive one (``qc_report.html``). The seven
figures answer one question each: which metrics are flagged (grid),
where the dataset lies against the reference datasets, how rho follows
depth, which samples behave differently, whether there is hidden
structure, whether more reads would add testable units and whether
null splits within a condition are calibrated.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import plotly.graph_objects as go  # noqa: E402
from plotly.subplots import make_subplots  # noqa: E402

from diuqc.flags import scope_kind  # noqa: E402
from diuqc.pipeline import QcResult  # noqa: E402
from diuqc.variance import dispersion_outliers  # noqa: E402

# Colour of every flag (colour-blind safe pairs green / red are also
# labelled in the grid).
FLAG_COLOURS = {"green": "#4caf50", "amber": "#ffb300", "red": "#e53935",
                "info": "#b0bec5", "grey": "#eeeeee"}
# Numeric code of every flag for the heat map.
FLAG_CODES = {"red": 0, "amber": 1, "green": 2, "info": 3, "grey": 4}
# Percentile below which (or above 100 minus which) a metric without
# cuts is shown against the references.
EXTREME_PERCENTILE = 5.0
# Colour of the dataset value and of the reference points.
DATASET_COLOUR = "#1e3a8a"
REFERENCE_COLOUR = "#6b7280"
# Width of a static figure in inches and height per row of panels.
FIG_WIDTH = 9.0
PANEL_HEIGHT = 3.2
# Bins of the p-value histogram.
P_BINS = 20


def grid_data(features: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Flags and values as metric x scope tables.

    Args:
        features: Flagged metric rows.

    Returns:
        Flag codes and values, metrics in rows and scopes in columns.
    """
    table = features.assign(code=features["flag"].map(FLAG_CODES))
    order = list(dict.fromkeys(table["metric"]))
    scopes = list(dict.fromkeys(table["scope"]))
    codes = table.pivot_table(index="metric", columns="scope",
                              values="code", aggfunc="min")
    values = table.pivot_table(index="metric", columns="scope",
                               values="value", aggfunc="first",
                               dropna=False)
    result = (codes.reindex(index=order, columns=scopes),
              values.reindex(index=order, columns=scopes))

    return result


def short_number(value: float) -> str:
    """Compact text of a value.

    Args:
        value: Number or NaN.

    Returns:
        Up to three significant digits, or an empty string.
    """
    result = "" if pd.isna(value) else f"{value:.3g}"

    return result


def static_grid(features: pd.DataFrame) -> plt.Figure:
    """Figure 1, static: flag of every metric in every scope.

    Args:
        features: Flagged metric rows.

    Returns:
        The figure.
    """
    codes, values = grid_data(features)
    colours = matplotlib.colors.ListedColormap(
        [FLAG_COLOURS[f] for f in FLAG_CODES])
    height = max(4.0, 0.22 * len(codes) + 1.5)
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, height))
    ax.imshow(codes.to_numpy(float), cmap=colours, vmin=-0.5, vmax=4.5,
              aspect="auto")
    for (i, j), value in np.ndenumerate(values.to_numpy(float)):
        if not np.isnan(codes.iloc[i, j]):
            ax.text(j, i, short_number(value), ha="center",
                    va="center", fontsize=6)
    ax.set_xticks(range(codes.shape[1]), codes.columns, rotation=30,
                  ha="right", fontsize=7)
    ax.set_yticks(range(codes.shape[0]), codes.index, fontsize=7)
    handles = [matplotlib.patches.Patch(color=FLAG_COLOURS[f], label=f)
               for f in FLAG_CODES]
    # Above the grid: below it the long scope labels would cover it.
    ax.legend(handles=handles, loc="lower center", ncol=5, fontsize=7,
              bbox_to_anchor=(0.5, 1.0), frameon=False)
    fig.tight_layout()
    result = fig

    return result


def interactive_grid(features: pd.DataFrame) -> go.Figure:
    """Figure 1, interactive: flag of every metric in every scope.

    Args:
        features: Flagged metric rows.

    Returns:
        The figure (hover shows value and reason).
    """
    codes, values = grid_data(features)
    reasons = features.pivot_table(index="metric", columns="scope",
                                   values="reason", aggfunc="first")
    reasons = reasons.reindex(index=codes.index, columns=codes.columns)
    text = values.map(short_number)
    scale = []
    for code, flag in enumerate(FLAG_CODES):
        scale += [[code / 5, FLAG_COLOURS[flag]],
                  [(code + 1) / 5, FLAG_COLOURS[flag]]]
    fig = go.Figure(go.Heatmap(
        z=codes.to_numpy(float), x=list(codes.columns),
        y=list(codes.index), zmin=-0.5, zmax=4.5, colorscale=scale,
        showscale=False, text=text.to_numpy(),
        texttemplate="%{text}", customdata=reasons.fillna("").to_numpy(),
        hovertemplate="%{y} · %{x}<br>%{text}<br>%{customdata}"
                      "<extra></extra>"))
    fig.update_layout(height=max(400, 18 * len(codes) + 120),
                      yaxis={"autorange": "reversed"},
                      margin={"l": 10, "r": 10, "t": 30, "b": 10})
    result = fig

    return result


def reference_data(features: pd.DataFrame, references: pd.DataFrame,
                   reads: str) -> pd.DataFrame:
    """Metrics to place among the references and the values of each.

    Args:
        features: Flagged metric rows.
        references: Output of ``load_references``.
        reads: ``short`` or ``long``.

    Returns:
        One row per metric with cuts (its worst scope) or without cuts
        and outside the central range of the references (its most
        extreme scope), with ``references`` (array of the reference
        values of the same technology and kind of scope).
    """
    rows = features[~features["scope"].str.contains("without")]
    extreme = (rows["ref_percentile"] - 50.0).abs()
    shown = (rows["flag"].isin(["green", "amber", "red"])
             | (extreme >= 50.0 - EXTREME_PERCENTILE))
    rows = rows[shown].assign(code=rows["flag"].map(FLAG_CODES),
                              extreme=-extreme)
    worst = rows.sort_values(["code", "extreme"]).drop_duplicates(
        "metric")
    same = references[references["reads"] == reads]
    worst = worst.assign(references=[
        same.loc[(same["metric"] == m)
                 & (same["scope"] == scope_kind(sc)), "value"
                 ].dropna().to_numpy(float)
        for m, sc in zip(worst["metric"], worst["scope"], strict=True)])
    result = worst.drop(columns=["code", "extreme"]).reset_index(
        drop=True)

    return result


def band_limits(row: pd.Series) -> tuple[float, float]:
    """Axis limits that show the cuts, the value and the references.

    Args:
        row: Row of ``reference_data``.

    Returns:
        Lower and upper limit.
    """
    points = np.concatenate([[row["value"], row["green_cut"],
                              row["amber_cut"]], row["references"]])
    low, high = float(np.nanmin(points)), float(np.nanmax(points))
    pad = 0.15 * (high - low) if high > low else 1.0
    result = (low - pad, high + pad)

    return result


def band_edges(row: pd.Series, limits: tuple[float, float]
               ) -> list[tuple[float, float, str]]:
    """Coloured bands of one metric.

    Args:
        row: Row of ``reference_data``.
        limits: Axis limits.

    Returns:
        (start, end, flag) of the green, amber and red bands; none
        for a metric without cuts.
    """
    green, amber = row["green_cut"], row["amber_cut"]
    if row["direction"] not in ("high", "low"):
        bands = []
    elif row["direction"] == "high":
        bands = [(limits[0], green, "green"), (green, amber, "amber"),
                 (amber, limits[1], "red")]
    else:
        bands = [(green, limits[1], "green"), (amber, green, "amber"),
                 (limits[0], amber, "red")]
    result = bands

    return result


def static_references(data: pd.DataFrame) -> plt.Figure:
    """Figure 2, static: the dataset against the reference datasets.

    Args:
        data: Output of ``reference_data``.

    Returns:
        The figure.
    """
    n = max(len(data), 1)
    fig, axes = plt.subplots(n, 1, figsize=(FIG_WIDTH, 0.7 * n + 0.6),
                             squeeze=False)
    for ax, (_, row) in zip(axes[:, 0], data.iterrows(), strict=False):
        limits = band_limits(row)
        for start, end, flag in band_edges(row, limits):
            ax.axvspan(start, end, color=FLAG_COLOURS[flag], alpha=0.35,
                       lw=0)
        ax.scatter(row["references"], np.zeros(len(row["references"])),
                   s=14, color=REFERENCE_COLOUR, zorder=3)
        ax.scatter([row["value"]], [0], marker="D", s=40,
                   color=DATASET_COLOUR, zorder=4)
        ax.set_xlim(limits)
        ax.set_yticks([])
        ax.set_ylabel(f"{row['metric']}\n{row['scope']}", rotation=0,
                      ha="right", va="center", fontsize=7)
        ax.tick_params(labelsize=7)
    if data.empty:
        axes[0, 0].text(0.5, 0.5, "No metric has cuts or lies outside the\n"
                        "central 90 % of the reference partitions",
                        ha="center", va="center")
        axes[0, 0].set_axis_off()
    fig.tight_layout()
    result = fig

    return result


def interactive_references(data: pd.DataFrame) -> go.Figure:
    """Figure 2, interactive: the dataset against the references.

    Args:
        data: Output of ``reference_data``.

    Returns:
        The figure.
    """
    n = max(len(data), 1)
    fig = make_subplots(rows=n, cols=1, vertical_spacing=0.25 / n,
                        subplot_titles=[f"{m} ({s})" for m, s in
                                        zip(data["metric"], data["scope"],
                                            strict=True)] or [""])
    for i, (_, row) in enumerate(data.iterrows(), start=1):
        limits = band_limits(row)
        for start, end, flag in band_edges(row, limits):
            fig.add_vrect(x0=start, x1=end, fillcolor=FLAG_COLOURS[flag],
                          opacity=0.35, line_width=0, row=i, col=1)
        fig.add_trace(go.Scatter(
            x=row["references"], y=np.zeros(len(row["references"])),
            mode="markers", marker={"color": REFERENCE_COLOUR},
            name="references", showlegend=i == 1), row=i, col=1)
        fig.add_trace(go.Scatter(
            x=[row["value"]], y=[0], mode="markers",
            marker={"color": DATASET_COLOUR, "symbol": "diamond",
                    "size": 11}, name="this dataset",
            showlegend=i == 1), row=i, col=1)
        fig.update_xaxes(range=limits, row=i, col=1)
        fig.update_yaxes(visible=False, row=i, col=1)
    fig.update_layout(height=110 * n + 80,
                      margin={"l": 10, "r": 10, "t": 40, "b": 10})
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


def static_rho(result: QcResult) -> plt.Figure:
    """Figure 3, static: rho against depth per condition.

    Args:
        result: Result of the QC.

    Returns:
        The figure.
    """
    conditions = list(result.fits)
    fig, axes = plt.subplots(1, len(conditions), sharey=True,
                             figsize=(FIG_WIDTH, PANEL_HEIGHT),
                             squeeze=False)
    for ax, condition in zip(axes[0], conditions, strict=True):
        table = rho_data(result, condition)
        top = np.quantile(table["rho"], 0.995)
        clipped = table["rho"].clip(lower=-0.05, upper=top)
        ax.hexbin(np.log10(table["depth"]), clipped, gridsize=40,
                  bins="log", cmap="Greys", mincnt=1)
        off = table["off_trend"].to_numpy()
        ax.scatter(np.log10(table["depth"][off]), clipped[off], s=4,
                   color=FLAG_COLOURS["red"], label="off the trend")
        order = np.argsort(table["depth"].to_numpy())
        ax.plot(np.log10(table["depth"].to_numpy()[order]),
                table["trend"].to_numpy()[order], color=DATASET_COLOUR,
                lw=1.5, label="trend")
        ax.set_title(condition, fontsize=9)
        ax.set_xlabel("log10 mean gene total", fontsize=8)
    axes[0, 0].set_ylabel("rho (moment estimate)", fontsize=8)
    axes[0, 0].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    result_fig = fig

    return result_fig


def interactive_rho(result: QcResult) -> go.Figure:
    """Figure 3, interactive: rho against depth per condition.

    Args:
        result: Result of the QC.

    Returns:
        The figure (hover shows the transcript).
    """
    conditions = list(result.fits)
    fig = make_subplots(rows=1, cols=len(conditions), shared_yaxes=True,
                        subplot_titles=conditions)
    for col, condition in enumerate(conditions, start=1):
        table = rho_data(result, condition).sort_values("depth")
        colours = np.where(table["off_trend"], FLAG_COLOURS["red"],
                           REFERENCE_COLOUR)
        fig.add_trace(go.Scattergl(
            x=table["depth"], y=table["rho"], mode="markers",
            marker={"size": 3, "color": colours, "opacity": 0.5},
            text=table["transcript"], name="units",
            hovertemplate="%{text}<br>depth %{x:.0f}<br>rho %{y:.3f}"
                          "<extra></extra>", showlegend=col == 1),
            row=1, col=col)
        fig.add_trace(go.Scatter(
            x=table["depth"], y=table["trend"], mode="lines",
            line={"color": DATASET_COLOUR}, name="trend",
            showlegend=col == 1), row=1, col=col)
        fig.update_xaxes(type="log", title_text="mean gene total",
                         row=1, col=col)
    fig.update_yaxes(title_text="rho", row=1, col=1)
    fig.update_layout(height=420, margin={"l": 10, "r": 10, "t": 40,
                                          "b": 10})
    result_fig = fig

    return result_fig


def static_samples(samples: pd.DataFrame) -> plt.Figure:
    """Figure 4, static: RLE of the residuals and sample variance.

    Args:
        samples: Per-sample table of the QC.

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
    boxes = left.bxp(stats_rows, showfliers=False, patch_artist=True)
    for patch, outlier in zip(boxes["boxes"], samples["outlier"],
                              strict=True):
        patch.set_facecolor(FLAG_COLOURS["red"] if outlier
                            else FLAG_COLOURS["info"])
    left.axhline(0, color="black", lw=0.5)
    left.set_ylabel("RLE of the residuals", fontsize=8)
    left.tick_params(axis="x", rotation=90, labelsize=6)
    colours = np.where(samples["outlier"], FLAG_COLOURS["red"],
                       DATASET_COLOUR)
    right.scatter(samples["total"], samples["variance"], c=colours, s=18)
    right.axhline(samples["fence"].iloc[0], color=FLAG_COLOURS["red"],
                  ls="--", lw=1, label="Q3 + 1.5 IQR")
    for name, row in samples[samples["outlier"]].iterrows():
        right.annotate(name, (row["total"], row["variance"]), fontsize=7)
    right.set_xscale("log")
    right.xaxis.set_major_formatter(matplotlib.ticker.EngFormatter())
    right.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    right.tick_params(labelsize=7)
    right.set_xlabel("library size", fontsize=8)
    right.set_ylabel("residual variance", fontsize=8)
    right.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    result = fig

    return result


def interactive_samples(samples: pd.DataFrame) -> go.Figure:
    """Figure 4, interactive: RLE of the residuals and sample variance.

    Args:
        samples: Per-sample table of the QC.

    Returns:
        The figure.
    """
    fig = make_subplots(rows=1, cols=2, column_widths=[0.65, 0.35],
                        subplot_titles=["RLE of the residuals",
                                        "variance against library size"])
    colours = np.where(samples["outlier"], FLAG_COLOURS["red"],
                       FLAG_COLOURS["info"])
    fig.add_trace(go.Box(
        x=samples.index, q1=samples["rle_q25"], median=samples["rle_q50"],
        q3=samples["rle_q75"], lowerfence=samples["rle_q5"],
        upperfence=samples["rle_q95"], marker_color=DATASET_COLOUR,
        name="RLE", showlegend=False), row=1, col=1)
    fig.add_trace(go.Scatter(
        x=samples["total"], y=samples["variance"], mode="markers",
        text=samples.index, marker={"color": colours, "size": 9,
                                    "line": {"color": DATASET_COLOUR,
                                             "width": 1}},
        hovertemplate="%{text}<br>library %{x:.3s}<br>variance %{y:.2f}"
                      "<extra></extra>", showlegend=False), row=1, col=2)
    fig.add_hline(y=samples["fence"].iloc[0], line_dash="dash",
                  line_color=FLAG_COLOURS["red"], row=1, col=2)
    fig.update_xaxes(type="log", row=1, col=2)
    fig.update_layout(height=420, margin={"l": 10, "r": 10, "t": 40,
                                          "b": 10})
    result = fig

    return result


def pca_colour(result: QcResult, condition: str) -> tuple[list, str]:
    """Labels that colour the PCA of one condition.

    Args:
        result: Result of the QC.
        condition: Condition.

    Returns:
        Label of every sample (first covariate that varies within the
        condition, or the sample name) and its name.
    """
    samples = result.fits[condition].units.samples
    labels, name = samples, "sample"
    for column in result.covariates.columns:
        values = result.covariates.loc[samples, column]
        if name == "sample" and values.nunique() > 1:
            labels, name = values.astype(str).to_list(), column
    result_labels = (list(labels), name)

    return result_labels


def static_structure(result: QcResult) -> plt.Figure:
    """Figure 5, static: PCA of the residuals and parallel analysis.

    Args:
        result: Result of the QC.

    Returns:
        The figure.
    """
    conditions = [c for c, p in result.pcas.items() if p is not None]
    n = max(len(conditions), 1)
    fig, axes = plt.subplots(n, 2, figsize=(FIG_WIDTH, PANEL_HEIGHT * n),
                             squeeze=False)
    for (left, right), condition in zip(axes, conditions, strict=False):
        pca = result.pcas[condition]
        labels, name = pca_colour(result, condition)
        codes, levels = pd.factorize(pd.Series(labels))
        scatter = left.scatter(pca["scores"][:, 0], pca["scores"][:, 1],
                               c=codes, cmap="tab10", s=30)
        if name != "sample":
            left.legend(scatter.legend_elements()[0], list(levels),
                        title=name, fontsize=7, title_fontsize=7,
                        frameon=False)
        for sample, x, y in zip(result.fits[condition].units.samples,
                                pca["scores"][:, 0], pca["scores"][:, 1],
                                strict=True):
            left.annotate(sample, (x, y), fontsize=6)
        left.set_title(f"{condition}: PC1 vs PC2", fontsize=9)
        k = np.arange(1, len(pca["shares"]) + 1)
        right.plot(k, pca["shares"], "o-", color=DATASET_COLOUR,
                   label="observed")
        right.plot(k, np.quantile(pca["null"], 0.95, axis=0), "--",
                   color=REFERENCE_COLOUR, label="permuted 95 %")
        right.set_xlabel("component", fontsize=8)
        right.set_ylabel("variance share", fontsize=8)
        right.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    result_fig = fig

    return result_fig


def interactive_structure(result: QcResult) -> go.Figure:
    """Figure 5, interactive: PCA of the residuals and parallel analysis.

    Args:
        result: Result of the QC.

    Returns:
        The figure.
    """
    conditions = [c for c, p in result.pcas.items() if p is not None]
    n = max(len(conditions), 1)
    titles = []
    for condition in conditions:
        titles += [f"{condition}: PC1 vs PC2", f"{condition}: scree"]
    fig = make_subplots(rows=n, cols=2, subplot_titles=titles or None)
    for i, condition in enumerate(conditions, start=1):
        pca = result.pcas[condition]
        labels, name = pca_colour(result, condition)
        samples = result.fits[condition].units.samples
        for level in dict.fromkeys(labels):
            member = np.array(labels) == level
            fig.add_trace(go.Scatter(
                x=pca["scores"][member, 0], y=pca["scores"][member, 1],
                mode="markers", text=np.array(samples)[member],
                name=f"{name}={level}", marker={"size": 9},
                hovertemplate="%{text}<extra></extra>"), row=i, col=1)
        k = np.arange(1, len(pca["shares"]) + 1)
        fig.add_trace(go.Scatter(x=k, y=pca["shares"], mode="lines+markers",
                                 line={"color": DATASET_COLOUR},
                                 name="observed", showlegend=i == 1),
                      row=i, col=2)
        fig.add_trace(go.Scatter(
            x=k, y=np.quantile(pca["null"], 0.95, axis=0), mode="lines",
            line={"color": REFERENCE_COLOUR, "dash": "dash"},
            name="permuted 95 %", showlegend=i == 1), row=i, col=2)
    fig.update_layout(height=360 * n, margin={"l": 10, "r": 10, "t": 40,
                                              "b": 10})
    result_fig = fig

    return result_fig


def static_saturation(curve: pd.DataFrame) -> plt.Figure:
    """Figure 6, static: testable units against the share of reads.

    Args:
        curve: Saturation table.

    Returns:
        The figure.
    """
    fig, ax = plt.subplots(figsize=(FIG_WIDTH / 2, PANEL_HEIGHT))
    for column, label in (("universe_mean1", "mean >= 1"),
                          ("universe_dm", "DRIMSeq filter")):
        ax.plot(curve["fraction"] * 100, curve[column], "o-", label=label)
    ax.set_xlabel("% of the reads", fontsize=8)
    ax.set_ylabel("testable units", fontsize=8)
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    result = fig

    return result


def interactive_saturation(curve: pd.DataFrame) -> go.Figure:
    """Figure 6, interactive: testable units against the share of reads.

    Args:
        curve: Saturation table.

    Returns:
        The figure.
    """
    fig = go.Figure()
    for column, label in (("universe_mean1", "mean >= 1"),
                          ("universe_dm", "DRIMSeq filter")):
        fig.add_trace(go.Scatter(x=curve["fraction"] * 100,
                                 y=curve[column], mode="lines+markers",
                                 name=label))
    fig.update_layout(height=360, xaxis_title="% of the reads",
                      yaxis_title="testable units",
                      margin={"l": 10, "r": 10, "t": 30, "b": 10})
    result = fig

    return result


def static_null(null_p: dict[str, np.ndarray | None]) -> plt.Figure:
    """Figure 7, static: p-values of the null splits per condition.

    Args:
        null_p: Pooled p-values of every condition (None if skipped).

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
                    va="center", transform=ax.transAxes)
        else:
            ax.hist(values, bins=P_BINS, range=(0, 1), density=True,
                    color=FLAG_COLOURS["info"], edgecolor="white")
            ax.axhline(1, color=FLAG_COLOURS["red"], ls="--", lw=1)
        ax.set_title(condition, fontsize=9)
        ax.set_xlabel("p-value of the null splits", fontsize=8)
    axes[0, 0].set_ylabel("density (1 = calibrated)", fontsize=8)
    fig.tight_layout()
    result = fig

    return result


def interactive_null(null_p: dict[str, np.ndarray | None]) -> go.Figure:
    """Figure 7, interactive: p-values of the null splits.

    Args:
        null_p: Pooled p-values of every condition (None if skipped).

    Returns:
        The figure.
    """
    conditions = list(null_p)
    fig = make_subplots(rows=1, cols=len(conditions), shared_yaxes=True,
                        subplot_titles=conditions)
    for col, condition in enumerate(conditions, start=1):
        values = null_p[condition]
        if values is not None:
            fig.add_trace(go.Histogram(
                x=values, xbins={"start": 0, "end": 1,
                                 "size": 1 / P_BINS},
                histnorm="probability density",
                marker_color=FLAG_COLOURS["info"], showlegend=False),
                row=1, col=col)
        fig.add_hline(y=1, line_dash="dash",
                      line_color=FLAG_COLOURS["red"], row=1, col=col)
    fig.update_layout(height=380, margin={"l": 10, "r": 10, "t": 40,
                                          "b": 10})
    result = fig

    return result


def all_figures(result: QcResult, references: pd.DataFrame
                ) -> dict[str, tuple]:
    """Static and interactive version of the seven figures.

    Args:
        result: Result of the QC.
        references: Rows of reference_features.tsv.

    Returns:
        Figure key -> (matplotlib figure, plotly figure).
    """
    ref = reference_data(result.features, references, result.reads)
    figures = {
        "flags": (static_grid(result.features),
                  interactive_grid(result.features)),
        "references": (static_references(ref),
                       interactive_references(ref)),
        "rho_depth": (static_rho(result), interactive_rho(result)),
        "samples": (static_samples(result.samples),
                    interactive_samples(result.samples)),
        "structure": (static_structure(result),
                      interactive_structure(result)),
        "saturation": (static_saturation(result.saturation),
                       interactive_saturation(result.saturation)),
        "null_splits": (static_null(result.null_p),
                        interactive_null(result.null_p))}
    output = figures

    return output
