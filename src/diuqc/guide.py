"""
guide.py

Reading guide of the diuQC report (``qc_guide.html``). For every
section of the report it explains what the module checks and shows
simulated examples side by side: how the figure looks when the data
behave as DIU methods expect, and how it looks when they do not, with
what to do in that case. The same chapters are embedded in the report
as panels that its question-mark buttons open, and also written as a
page of their own. The data are simulated with a fixed seed, so the
guide is the same for every dataset; it is drawn with the style of the
static figures of the report.

Version: 0.2
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import base64
import functools
import html
import io
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

from diuqc.density import DENSE_PI0, DENSE_SIGMA
from diuqc.flags import load_references
from diuqc.glossary import MODULE_TITLES
from diuqc.io import write_text
from diuqc.plots import (
    AXIS,
    BAND,
    FIG_WIDTH,
    FLAG_COLOURS,
    INK,
    INK_2,
    MUTED,
    SERIES,
    STATIC_STYLE,
    null_reference,
    outlier_reference,
    saturation_reference,
    structure_reference,
)
from diuqc.quantifier import tie_cut
from diuqc.theme import (
    GUIDE_FILE,
    PANEL_PREFIX,
    STATUS,
    page,
    percentile_track,
    section_head,
    status_chip,
)

# Seed of the simulated examples.
SEED = 7
# Resolution of the figures of the guide.
GUIDE_DPI = 130
# Height of one row of panels in inches.
ROW_HEIGHT = 2.7
# Colours of the two simulated conditions.
COLOUR_A, COLOUR_B = SERIES[0], SERIES[1]
# Height of the first p-value bin typical of the long-read reference
# partitions and its 95th percentile (``plots.null_reference``).
REFERENCE_LEVELS = null_reference(load_references(), "long")
# Saturation with 75 % of the reads among the long-read reference
# partitions: 5th percentile, median and 95th percentile.
SATURATION_LEVELS = saturation_reference(load_references(), "long")
# Share of units off the rho trend among the long-read reference
# partitions: median and 95th percentile.
OUTLIER_LEVELS = outlier_reference(load_references(), "long")
# Share of the first component over its mean after permuting among the
# long-read reference partitions: median and 95th percentile.
STRUCTURE_LEVELS = structure_reference(load_references(), "long")
# Spread of the lot effect in the two examples of parallel analysis:
# it gives a first component about as strong as in a typical
# reference partition and one well beyond their 95th percentile. The
# PCA example draws the expected case without a lot effect.
LOT_EFFECTS = (0.7, 1.8)
# Labels of the two columns of every example.
GOOD_LABEL = "Expected"
BAD_LABEL = "Warning sign"


@dataclass(frozen=True)
class Example:
    """One simulated example: a figure with a good and a bad column.

    Attributes:
        title: Title of the example.
        draw: Function that returns the figure.
        good: How the expected case looks.
        bad: How the warning sign looks and what it means.
        action: What to do when the dataset looks like the bad case.
    """

    title: str
    draw: Callable[[np.random.Generator], plt.Figure]
    good: str
    bad: str
    action: str


@dataclass(frozen=True)
class Chapter:
    """One section of the guide.

    Attributes:
        anchor: Id of the section (the module of the report).
        title: Title.
        plain: What the section is about, in plain words for readers
            without a background in statistics.
        intro: What the section of the report checks.
        examples: Simulated examples.
    """

    anchor: str
    title: str
    plain: str
    intro: str
    examples: tuple[Example, ...]


def pair_figure(n_rows: int = 1) -> tuple[plt.Figure, np.ndarray]:
    """Figure with an expected column and a warning-sign column.

    Args:
        n_rows: Rows of panels.

    Returns:
        The figure and its axes (rows x 2).
    """
    fig, axes = plt.subplots(n_rows, 2, squeeze=False,
                             figsize=(FIG_WIDTH, ROW_HEIGHT * n_rows + 0.4))
    for x, label, colour in ((0.27, GOOD_LABEL, FLAG_COLOURS["green"]),
                             (0.77, BAD_LABEL, FLAG_COLOURS["red"])):
        fig.text(x, 0.985, label, ha="center", va="top", fontsize=10,
                 fontweight="bold", color=colour)
    result = (fig, axes)

    return result


def finish(fig: plt.Figure) -> plt.Figure:
    """Lay out a pair figure under its column labels.

    Args:
        fig: Output of ``pair_figure``.

    Returns:
        The same figure.
    """
    top = 1 - 0.32 / fig.get_size_inches()[1]
    fig.tight_layout(rect=(0, 0, 1, top))
    result = fig

    return result


def cramer_v(table: np.ndarray) -> float:
    """Cramér's V of a contingency table.

    Args:
        table: Counts, levels x conditions.

    Returns:
        V in [0, 1].
    """
    total = table.sum()
    expected = np.outer(table.sum(axis=1), table.sum(axis=0)) / total
    chi2 = float(((table - expected) ** 2 / expected).sum())
    result = float(np.sqrt(chi2 / (total * (min(table.shape) - 1))))

    return result


def draw_covariate(rng: np.random.Generator) -> plt.Figure:
    """Covariate balanced across the conditions or tied to them.

    Args:
        rng: Random generator (unused; the tables are fixed).

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    tables = (np.array([[3, 3], [3, 3]]), np.array([[5, 0], [1, 6]]))
    for ax, table in zip(axes[0], tables, strict=True):
        bottom = np.zeros(2)
        for level, colour in zip(table, (AXIS, INK_2), strict=True):
            ax.bar(["A", "B"], level, bottom=bottom, color=colour,
                   width=0.55, edgecolor="white")
            bottom += level
        ax.set_ylim(0, 8)
        ax.set_ylabel("samples")
        ax.set_title(f"lot against condition: Cramér's V = "
                     f"{cramer_v(table):.2f}")
        ax.legend(["lot L1", "lot L2"], loc="upper center", ncol=2,
                  fontsize=7)
    result = finish(fig)

    return result


def draw_library(rng: np.random.Generator) -> plt.Figure:
    """Library sizes similar or shifted between the conditions.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    cases = (((20, 20), (3, 3)), ((12, 27), (2, 3)))
    for ax, (means, sds) in zip(axes[0], cases, strict=True):
        sizes = [rng.normal(m, s, 6) for m, s in zip(means, sds,
                                                      strict=True)]
        for i, (values, colour) in enumerate(zip(sizes, (COLOUR_A,
                                                         COLOUR_B),
                                                 strict=True)):
            x = i + rng.uniform(-0.12, 0.12, len(values))
            ax.scatter(x, values, s=34, color=colour, edgecolor="white")
        wins = (sizes[1][:, None] > sizes[0][None, :]).mean()
        ax.set_xticks([0, 1], ["A", "B"])
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylim(0, 35)
        ax.set_ylabel("library size (million reads)")
        ax.set_title(f"rank-biserial |r| = {abs(2 * wins - 1):.2f}")
    result = finish(fig)

    return result


def draw_saturation(rng: np.random.Generator) -> plt.Figure:
    """Saturation curves: typical of the references or far below them.

    Args:
        rng: Random generator (unused; the curves are smooth).

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    fractions = np.array([0.25, 0.5, 0.75, 1.0])
    low, typical, high = SATURATION_LEVELS
    # Each curve grows as a power of the fraction of reads, with the
    # exponent that puts it at the wanted share with 75 % of the reads.
    cases = ((typical, typical - 0.03), (low - 0.15, low - 0.05))
    for ax, shares in zip(axes[0], cases, strict=True):
        ax.axhline(100, color=MUTED, ls="--", lw=1)
        ax.plot([75, 75], [100 * low, 100 * high], color=AXIS, lw=9,
                solid_capstyle="butt", zorder=1,
                label="references, 5-95 %")
        ax.plot([72, 78], [100 * typical] * 2, color=INK_2, lw=1.4,
                zorder=2, label="references, typical")
        for share, label, colour in zip(
                shares, ("DRIMSeq filter", "mean >= 1"), (INK, MUTED),
                strict=True):
            power = np.log(share) / np.log(0.75)
            ax.plot(fractions * 100, 100 * fractions ** power, "o-",
                    color=colour, lw=1.5, ms=4, label=label, zorder=3)
        ax.set_ylim(0, 110)
        ax.set_xlabel("% of the reads")
        ax.set_ylabel("% of the testable units\nwith all reads")
        ax.set_title(f"DRIMSeq filter with 75 % of the reads: "
                     f"{100 * shares[0]:.0f} %")
        ax.legend(fontsize=7, loc="center right")
    result = finish(fig)

    return result


def simulate_rho(rng: np.random.Generator, tail: float,
                 scale: float = 1.0) -> dict[str, np.ndarray]:
    """Depth, rho and its trend for a set of simulated units.

    Args:
        rng: Random generator.
        tail: Share of units with inflated rho.
        scale: Factor on every rho (a noisier condition).

    Returns:
        ``depth``, ``rho``, ``trend`` and ``off`` (units well above
        the trend) per unit.
    """
    n = 3000
    depth = np.exp(rng.normal(4.2, 1.2, n))
    trend = scale * (0.015 + 0.25 / (depth + 10))
    rho = trend * np.exp(rng.normal(0, 0.45, n))
    inflated = rng.random(n) < tail
    rho[inflated] *= np.exp(rng.normal(2.0, 0.4, inflated.sum()))
    rho += rng.normal(0, 0.3 / depth)
    off = rho > 3.5 * trend + 0.6 / depth
    result = {"depth": depth, "rho": rho, "trend": trend, "off": off}

    return result


def draw_rho(rng: np.random.Generator) -> plt.Figure:
    """rho against depth with few or many units off the trend.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    # Inflated shares that give about the typical share of units off the
    # trend and about twice the 95th percentile of the references.
    for ax, tail in zip(axes[0], (0.02, 0.12), strict=True):
        units = simulate_rho(rng, tail)
        x = np.log10(units["depth"])
        y = np.clip(units["rho"], -0.05, 0.3)
        ax.hexbin(x, y, gridsize=40, bins="log", cmap="Greys", mincnt=1,
                  linewidths=0)
        off = units["off"]
        ax.scatter(x[off], y[off], s=4, color=COLOUR_A, linewidths=0,
                   label="off the trend")
        order = np.argsort(x)
        ax.plot(x[order], units["trend"][order], color=INK, lw=1.5,
                label="trend")
        ax.set_ylim(-0.05, 0.3)
        ax.set_xlabel("log10 mean gene total")
        ax.set_ylabel("rho (overdispersion)")
        ax.set_title(f"{100 * off.mean():.1f} % of {len(off)} units off "
                     f"the trend\nreferences: typical "
                     f"{100 * OUTLIER_LEVELS[0]:.1f} %, 95 % "
                     f"{100 * OUTLIER_LEVELS[1]:.1f} %", fontsize=9)
        ax.legend(fontsize=7, loc="upper right")
    result = finish(fig)

    return result


def draw_ratio(rng: np.random.Generator) -> plt.Figure:
    """rho of two conditions alike or one condition much noisier.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    bins = np.linspace(-2.6, 0, 40)
    for ax, scale in zip(axes[0], (1.1, 3.2), strict=True):
        rho_a = simulate_rho(rng, 0.02)["rho"]
        rho_b = simulate_rho(rng, 0.02, scale)["rho"]
        for values, colour, label in ((rho_a, COLOUR_A, "A"),
                                      (rho_b, COLOUR_B, "B")):
            # Moment estimates can be zero or negative; they have no
            # logarithm and are left out of the histogram.
            ax.hist(np.log10(values[values > 0]), bins=bins,
                    color=colour, histtype="step", lw=1.8, label=label)
        ratio = np.quantile(rho_b, 0.9) / np.quantile(rho_a, 0.9)
        ax.set_xlabel("log10 rho")
        ax.set_ylabel("units")
        ax.set_title(f"variance ratio (90th percentiles) = {ratio:.1f}")
        ax.legend(fontsize=7)
    result = finish(fig)

    return result


def residual_pca(residuals: np.ndarray, rng: np.random.Generator,
                 n_perm: int = 60) -> dict[str, np.ndarray]:
    """PCA of residuals and parallel analysis by permutation.

    Args:
        residuals: Samples x units.
        rng: Random generator.
        n_perm: Permutations.

    Returns:
        ``scores`` (samples x 2), ``shares``, ``null`` (95 %
        quantile of the shares after permuting every unit) and
        ``excess`` (share of the first component over its mean after
        permuting).
    """
    def shares_of(matrix: np.ndarray) -> np.ndarray:
        centred = matrix - matrix.mean(axis=0)
        values = np.linalg.svd(centred, compute_uv=False) ** 2
        output = values / values.sum()

        return output

    centred = residuals - residuals.mean(axis=0)
    left, values, _ = np.linalg.svd(centred, full_matrices=False)
    null = np.array([shares_of(rng.permuted(residuals, axis=0))
                     for _ in range(n_perm)])
    result = {"scores": left[:, :2] * values[:2],
              "shares": values ** 2 / (values ** 2).sum(),
              "null": np.quantile(null, 0.95, axis=0)}
    result["excess"] = float(result["shares"][0] / null[:, 0].mean())

    return result


def structure_case(rng: np.random.Generator, batch: float
                   ) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Residuals of ten samples of one condition from two lots.

    Args:
        rng: Random generator.
        batch: Spread of the effect of lot L2 on 40 % of the units
            (0 for no lot effect).

    Returns:
        Lot of every sample and the output of ``residual_pca``.
    """
    lots = np.array(["L1"] * 5 + ["L2"] * 5)
    residuals = rng.normal(0, 1, (10, 400))
    effect = rng.normal(0, batch, 400) * (rng.random(400) < 0.4)
    residuals[lots == "L2"] += effect
    result = (lots, residual_pca(residuals, rng))

    return result


def draw_pca(rng: np.random.Generator) -> plt.Figure:
    """Samples on PC1 and PC2: one cloud or split by a strong lot.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    for ax, batch in zip(axes[0], (0.0, LOT_EFFECTS[1]), strict=True):
        lots, pca = structure_case(rng, batch)
        for lot, marker in (("L1", "o"), ("L2", "s")):
            member = lots == lot
            ax.scatter(pca["scores"][member, 0], pca["scores"][member, 1],
                       s=40, marker=marker, color=COLOUR_A,
                       edgecolor="white", label=f"lot = {lot}")
        ax.set_xlabel("PC1")
        ax.set_ylabel("PC2")
        ax.set_title("samples of A on PC1 and PC2")
        ax.legend(fontsize=7)
    result = finish(fig)

    return result


def draw_scree(rng: np.random.Generator) -> plt.Figure:
    """Variance of each component against the permutation line.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    k = np.arange(1, 10)
    for ax, batch in zip(axes[0], LOT_EFFECTS, strict=True):
        _, pca = structure_case(rng, batch)
        ax.plot(k, pca["shares"][:9], "o-", color=COLOUR_A,
                label="observed")
        ax.plot(k, pca["null"][:9], "--", color=MUTED,
                label="shuffled data, 95 %")
        base = pca["shares"][0] / pca["excess"]
        for level, style, label in zip(
                STRUCTURE_LEVELS, ("-", ":"),
                ("PC1 in the references, typical",
                 "PC1 in the references, 95 %"), strict=True):
            ax.plot([0.7, 1.3], [level * base] * 2, ls=style, color=INK,
                    lw=1.4, label=label)
        ax.set_xlabel("component")
        ax.set_ylabel("share of variance")
        ax.set_title(f"PC1 {pca['excess']:.2f} x the shuffled data\n"
                     f"references: typical {STRUCTURE_LEVELS[0]:.2f} x, "
                     f"95 % {STRUCTURE_LEVELS[1]:.2f} x", fontsize=9)
        ax.legend(fontsize=7)
    result = finish(fig)

    return result


def draw_rle(rng: np.random.Generator) -> plt.Figure:
    """Residual boxes of every sample: alike or one sample apart.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    names = [f"A{i}" for i in range(1, 5)] + [f"B{i}" for i in range(1, 5)]
    colours = [COLOUR_A] * 4 + [COLOUR_B] * 4
    for ax, bad in zip(axes[0], (False, True), strict=True):
        data = [rng.normal(0, 0.3, 800) for _ in names]
        if bad:
            data[2] = rng.normal(0.25, 0.75, 800)
        boxes = ax.boxplot(data, whis=(5, 95), showfliers=False,
                           patch_artist=True, widths=0.6,
                           medianprops={"color": INK},
                           whiskerprops={"color": MUTED},
                           capprops={"color": MUTED})
        for patch, colour in zip(boxes["boxes"], colours, strict=True):
            patch.set_facecolor(colour)
            patch.set_edgecolor("white")
        ax.set_xticks(range(1, 9), names)
        if bad:
            ax.get_xticklabels()[2].set_color(FLAG_COLOURS["red"])
            ax.get_xticklabels()[2].set_fontweight("bold")
        ax.axhline(0, color=INK_2, lw=0.6)
        ax.set_ylim(-1.8, 1.8)
        ax.set_ylabel("RLE of the residuals")
        ax.set_title("residuals of each sample")
    result = finish(fig)

    return result


def draw_fence(rng: np.random.Generator) -> plt.Figure:
    """Residual variance of the samples below or above the fence.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    for ax, bad in zip(axes[0], (False, True), strict=True):
        total = np.exp(rng.normal(np.log(2e7), 0.3, 10))
        variance = rng.normal(1.0, 0.08, 10)
        if bad:
            variance[3] = 1.9
        q1, q3 = np.quantile(variance, [0.25, 0.75])
        fence = q3 + 1.5 * (q3 - q1)
        colours = [COLOUR_A] * 5 + [COLOUR_B] * 5
        ax.scatter(total, variance, s=30, color=colours,
                   edgecolor="white")
        flagged = variance > fence
        ax.scatter(total[flagged], variance[flagged], s=80,
                   facecolor="none", edgecolor=FLAG_COLOURS["red"],
                   linewidth=1.5)
        ax.axhline(fence, color=FLAG_COLOURS["red"], ls="--", lw=1)
        ax.annotate("fence Q3 + 1.5 IQR", (total.min(), fence),
                    xytext=(0, 4), textcoords="offset points",
                    fontsize=7, color=INK_2)
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(matplotlib.ticker.EngFormatter())
        ax.xaxis.set_minor_formatter(matplotlib.ticker.EngFormatter())
        ax.tick_params(axis="x", which="minor", labelsize=6)
        ax.set_ylim(0.6, 2.1)
        ax.set_xlabel("library size")
        ax.set_ylabel("residual variance")
        ax.set_title(f"{int(flagged.sum())} sample(s) above the fence")
    result = finish(fig)

    return result


def draw_genetic(rng: np.random.Generator) -> plt.Figure:
    """Usage of six units: one cloud each or genotype clusters.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    n_units, n_samples = 6, 12
    levels = np.array([0.12, 0.5, 0.86])
    for ax, split_units, title in (
            (axes[0, 0], 0, "one cloud per unit"),
            (axes[0, 1], 4, "4 of 6 units split, as genotypes")):
        for row in range(n_units):
            centre = rng.uniform(0.2, 0.8)
            if row < split_units:
                genotype = rng.choice(3, n_samples, p=[0.3, 0.45, 0.25])
                usage = levels[genotype] + rng.normal(0, 0.03, n_samples)
            else:
                usage = rng.beta(centre * 60, (1 - centre) * 60,
                                 n_samples)
            ax.scatter(np.clip(usage, 0, 1), np.full(n_samples, row),
                       s=26, color=COLOUR_A, edgecolor="white")
        ax.set_yticks(range(n_units),
                      [f"isoform {i + 1}" for i in range(n_units)])
        ax.invert_yaxis()
        ax.set_xlim(-0.02, 1.02)
        ax.set_xlabel("usage in each replicate of A")
        ax.set_title(title)
    result = finish(fig)

    return result


def draw_tie_pairs(rng: np.random.Generator) -> plt.Figure:
    """Counts of isoform pairs: chance ties or ties set by the software.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    n_pairs, n_samples = 60, 10
    mean = np.exp(rng.uniform(np.log(2), np.log(80), (n_pairs, 1)))
    # Each isoform of an independent pair has its own expression.
    ratio = np.exp(rng.normal(0, 1, (n_pairs, 1)))
    first = rng.poisson(mean, (n_pairs, n_samples))
    independent = rng.poisson(mean * ratio, (n_pairs, n_samples))
    # In the warning case the quantifier splits the reads of most pairs
    # equally, so the two isoforms get the same count in every sample.
    split = rng.random(n_pairs) < 0.7
    shared = np.where(split[:, None], first, independent)
    for ax, second in zip(axes[0], (independent, shared), strict=True):
        x, y = first.ravel() + 1, second.ravel() + 1
        equal = x == y
        ax.scatter(x[~equal], y[~equal], s=6, color=AXIS, linewidths=0,
                   label="different counts")
        ax.scatter(x[equal], y[equal], s=8, color=INK, linewidths=0,
                   label="same count (tie)")
        ax.plot([1, 300], [1, 300], ls="--", color=MUTED, lw=1)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.8, 300)
        ax.set_ylim(0.8, 300)
        ax.set_xlabel("count of isoform 1 + 1")
        ax.set_ylabel("count of isoform 2 + 1")
        ax.set_title(f"{equal.mean():.0%} of the points on the diagonal")
        ax.legend(fontsize=7, loc="upper left")
    result = finish(fig)

    return result


def draw_tie_share(rng: np.random.Generator) -> plt.Figure:
    """Share of genes with a tied pair: near chance or far above it.

    Args:
        rng: Random generator (unused; the shares are fixed).

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    chance = 4.8
    cut = 100 * tie_cut({"expected": chance / 100})
    for ax, observed in zip(axes[0], (5.5, 21.0), strict=True):
        ax.barh(["in your data", "expected by chance"], [observed, chance],
                color=[INK, AXIS], height=0.5)
        ax.axvline(cut, ls=":", color=INK, lw=1.4,
                   label=f"amber cut ({cut:.1f} %)")
        ax.invert_yaxis()
        ax.set_xlim(0, 25)
        ax.set_xlabel("% of genes with two isoforms tied")
        ax.set_title(f"{observed / chance:.1f} x the chance rate")
        ax.legend(fontsize=7, loc="center right")
    result = finish(fig)

    return result


def null_with_excess(rng: np.random.Generator, excess: float,
                     n_values: int = 6000) -> np.ndarray:
    """p-values of null splits with a given excess below 0.05.

    Args:
        rng: Random generator.
        excess: Share of p < 0.05 over 0.05 (1 = flat).
        n_values: Number of p-values.

    Returns:
        Flat p-values mixed with a share of small ones.
    """
    # The small p-values come from a beta(0.5, 8), which puts about
    # 0.63 of its mass below 0.05; the share solves the excess.
    small_mass = 0.63
    share = (excess - 1) * 0.05 / (small_mass - 0.05)
    n_small = int(round(np.clip(share, 0, 1) * n_values))
    result = np.concatenate([rng.uniform(0, 1, n_values - n_small),
                             rng.beta(0.5, 8, n_small)])

    return result


def draw_null(rng: np.random.Generator) -> plt.Figure:
    """p-values of null splits: a typical peak or a large one.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    typical, upper = REFERENCE_LEVELS
    for ax, excess in zip(axes[0], (typical, 1.6 * upper), strict=True):
        values = null_with_excess(rng, excess)
        density, edges = np.histogram(values, bins=20, range=(0, 1),
                                      density=True)
        ax.bar((edges[:-1] + edges[1:]) / 2, density, width=0.045,
               color=COLOUR_A)
        ax.axhline(1, color=INK, ls="--", lw=1)
        for level, style, label in zip(
                REFERENCE_LEVELS, ("-", ":"),
                ("typical of the references", "95 % of the references"),
                strict=True):
            ax.plot([0, 0.1], [level, level], ls=style, color=INK, lw=1.4)
            ax.annotate(label, (0.1, level), xytext=(4, 0),
                        textcoords="offset points", va="center",
                        fontsize=7, color=INK_2)
        ax.set_ylim(0, 4.2)
        ax.set_xlabel("p-value of the null splits")
        ax.set_ylabel("density")
        ax.set_title(f"small p-values: {(values < 0.05).mean() / 0.05:.1f}"
                     f" x the expected")
    result = finish(fig)

    return result


def draw_density(rng: np.random.Generator) -> plt.Figure:
    """z-scores of the contrast: theoretical null or wide null.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    good = np.concatenate([rng.normal(0, 1, 9500),
                           rng.normal(0, 3.5, 500)])
    bad = np.concatenate([rng.normal(0, 1.7, 6000),
                          rng.normal(0, 3.5, 4000)])
    grid = np.linspace(-6, 6, 300)
    for ax, values in zip(axes[0], (good, bad), strict=True):
        q1, q3 = np.quantile(values, [0.25, 0.75])
        sigma = (q3 - q1) / 1.349
        ax.hist(values, bins=np.linspace(-6, 6, 61), density=True,
                color=COLOUR_A, alpha=0.6)
        ax.plot(grid, np.exp(-grid ** 2 / 2) / np.sqrt(2 * np.pi), "--",
                color=INK, lw=1, label="theoretical null N(0, 1)")
        ax.plot(grid, np.exp(-(grid / sigma) ** 2 / 2)
                / (sigma * np.sqrt(2 * np.pi)), color=INK_2, lw=1.8,
                label="empirical null")
        ax.set_xlabel("z-score of the contrast")
        ax.set_ylabel("density")
        ax.set_ylim(0, 0.45)
        ax.set_title(f"width of the null sigma* = {sigma:.2f}")
        ax.legend(fontsize=7, loc="upper right")
    result = finish(fig)

    return result


def draw_strata(rng: np.random.Generator) -> plt.Figure:
    """Width of the null per depth stratum: near 1 or above the cut.

    Args:
        rng: Random generator (unused; the strata are fixed).

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    depth = np.array([8.0, 60.0, 1500.0])
    cases = ((np.array([1.08, 1.05, 1.01]), np.array([0.95, 0.93, 0.97])),
             (np.array([1.82, 1.31, 1.08]), np.array([0.52, 0.81, 0.92])))
    for ax, (sigma, pi0) in zip(axes[0], cases, strict=True):
        ax.plot(depth, sigma, "o-", color=INK, ms=5)
        for x, y, share in zip(depth, sigma, pi0, strict=True):
            ax.annotate(f"pi0 {share:.2f}", (x, y), xytext=(0, 6),
                        textcoords="offset points", ha="center",
                        fontsize=7, color=INK_2)
        ax.axhline(1, color=MUTED, lw=1)
        ax.axhline(DENSE_SIGMA, color=FLAG_COLOURS["red"], ls="--", lw=1)
        ax.annotate(f"dense-signal cut {DENSE_SIGMA} (with pi0 < "
                    f"{DENSE_PI0})", (depth.max(), DENSE_SIGMA),
                    xytext=(0, 4), textcoords="offset points", ha="right",
                    fontsize=7, color=INK_2)
        ax.set_xscale("log")
        ax.set_ylim(0.5, 2.1)
        ax.set_xlabel("depth of the stratum (mean gene total)")
        ax.set_ylabel("sigma* (width of the null)")
        ax.set_title("width of the null per depth stratum")
    result = finish(fig)

    return result


def draw_percentile(rng: np.random.Generator) -> plt.Figure:
    """A value among the reference partitions: central or extreme.

    Args:
        rng: Random generator.

    Returns:
        The figure.
    """
    fig, axes = pair_figure()
    reference = np.exp(rng.normal(np.log(0.03), 0.5, 550))
    low, high = np.quantile(reference, [0.05, 0.95])
    for ax, quantile in zip(axes[0], (0.48, 0.985), strict=True):
        value = float(np.quantile(reference, quantile))
        ax.hist(reference, bins=40, color=AXIS)
        ax.axvspan(reference.min(), low, color=BAND, zorder=0)
        ax.axvspan(high, reference.max(), color=BAND, zorder=0)
        ax.axvline(value, color=COLOUR_A, lw=2.5)
        ax.set_xlabel("metric (e.g. median rho) in 550 null partitions")
        ax.set_ylabel("partitions")
        ax.set_title(f"dataset at percentile {100 * quantile:.0f}")
    result = finish(fig)

    return result


def figure_html(fig: plt.Figure, alt: str) -> str:
    """Figure as an inline PNG image.

    Args:
        fig: Figure (closed afterwards).
        alt: Alternative text.

    Returns:
        The ``img`` element.
    """
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=GUIDE_DPI)
    plt.close(fig)
    data = base64.b64encode(buffer.getvalue()).decode("ascii")
    result = (f"<img src='data:image/png;base64,{data}' "
              f"alt='{html.escape(alt, quote=True)}' loading='lazy'>")

    return result


def chapters() -> tuple[Chapter, ...]:
    """Content of the module sections of the guide.

    Returns:
        One chapter per module of the report, in its order.
    """
    result = (
        Chapter("design", MODULE_TITLES["design"],
                "An experiment can only separate the effect of the "
                "condition from everything else if the other factors "
                "are spread evenly across the conditions. A batch "
                "effect is a technical difference between groups of "
                "samples processed separately: a different extraction "
                "day, kit, lot or sequencing run. If every sample of "
                "condition A was processed in batch 1 and every "
                "sample of B in batch 2, any difference between A and "
                "B could be the batch and not the biology, and no "
                "statistics can tell them apart afterwards. "
                "Replicates (independent individuals, animals or "
                "cultures per condition) are what lets a test tell a "
                "real difference from chance: with fewer than three "
                "per condition, the share of false discoveries cannot "
                "be controlled.",
                "The design checks are the only ones with fixed cuts: "
                "enough replicates per condition, recorded covariates "
                "not tied to the condition and library sizes that do "
                "not differ between the conditions.", (
                    Example("Library size against the condition",
                            draw_library,
                            "Library sizes overlap between the "
                            "conditions.",
                            "Every library of B is deeper than every "
                            "library of A: units are detected and "
                            "measured differently in the two "
                            "conditions.",
                            "Downsample the deeper condition, or read "
                            "the calls of shallow units with care."),
                    Example("A covariate against the condition",
                            draw_covariate,
                            "Each lot holds samples of both conditions, "
                            "so the effect of the lot and the effect of "
                            "the condition can be separated.",
                            "Almost every sample of A comes from one lot "
                            "and every sample of B from the other: a "
                            "difference between A and B may be a "
                            "difference between lots.",
                            "Check whether the covariate is a technical "
                            "batch; do not correct for an unbalanced "
                            "batch blindly, since that can create false "
                            "differences."))),
        Chapter("depth", MODULE_TITLES["depth"],
                "Isoforms are measured by counting reads. With few "
                "reads, the share of a gene's reads that an isoform "
                "takes is very uncertain: 3 of 5 reads is 60 %, but "
                "by chance alone it could have been 20 % or 100 %. "
                "That is why DIU methods only test isoforms with "
                "enough reads, the testable units. The DRIMSeq filter "
                "is the standard rule of DIU workflows (DRIMSeq, "
                "DEXSeq): a gene with at least 10 reads and an isoform "
                "with at least 10 reads and 10 % of its gene, in as "
                "many samples as the smallest condition. 'mean >= 1' "
                "is a looser count: every isoform with at least one "
                "read on average. To see whether sequencing deeper "
                "would add testable units, diuQC throws away part of "
                "the reads at random and counts the units again. If "
                "the curve has reached a plateau, more reads would "
                "add little. Datasets almost never reach it: long-read "
                "datasets keep 70-90 % of their units with 75 % of "
                "the reads, short-read datasets 95-100 %. What "
                "matters is whether your curve is far below the "
                "reference range of its technology.",
                "How many reads the units have and how many units can be "
                "tested. The saturation curve subsamples the reads and "
                "counts the testable units at every fraction, as a "
                "percentage of the units with all the reads. The grey "
                "bar at 75 % is the range of the reference partitions of "
                "the same technology and the black tick their typical "
                "value; the bar applies to the DRIMSeq curve.", (
                    Example("Saturation of the testable units",
                            draw_saturation,
                            "The DRIMSeq curve passes 75 % of the reads "
                            "near the black tick: the dataset is as "
                            "close to saturation as most datasets of its "
                            "technology. The curve still rises, as in "
                            "nearly every real dataset.",
                            "The DRIMSeq curve passes 75 % of the reads "
                            "below the grey bar: losing a quarter of the "
                            "reads would lose many more testable units "
                            "than in other datasets, so many units are "
                            "just below the filter.",
                            "More reads per sample would add testable "
                            "units; until then, missing isoforms may "
                            "simply be too shallow. The table gives the "
                            "share of units limited by depth rather "
                            "than by replicates."),)),
        Chapter("variance", MODULE_TITLES["variance"],
                "Variance measures how much a value changes between "
                "replicates of the same condition. Here the value is "
                "the usage of an isoform: the share of its gene's "
                "reads that it takes (for example, isoform 1 = 30 % "
                "of the gene). Even identical samples differ a "
                "little, because reads are a random sample, like "
                "tossing a coin. rho measures the extra variation on "
                "top of that coin-tossing noise, which comes from "
                "biology (individuals differ) or from the technique. "
                "rho = 0 means the replicates agree as well as chance "
                "allows; rho = 0.1 means they differ clearly. A DIU "
                "test weighs the difference between conditions "
                "against this variation: when replicates disagree a "
                "lot, real changes are harder to see, and when a "
                "method underestimates the variation, it reports "
                "changes that are not there.",
                "rho is the overdispersion of the usage of an isoform "
                "between replicates, beyond the sampling noise of the "
                "reads. DIU methods share one trend of rho with depth "
                "across units, so the shape of the cloud matters as much "
                "as its level.", (
                    Example("rho against depth", draw_rho,
                            "The units scatter evenly around the trend; "
                            "about as many lie far above it as in most "
                            "datasets of the technology (the typical "
                            "share in the title). Every real dataset "
                            "has some.",
                            "Many more units lie far above the trend "
                            "than the 95 % of the references: methods "
                            "that shrink every unit towards the trend "
                            "underestimate their variance and can call "
                            "them.",
                            "Look at the units off the trend (hover them "
                            "in the report); isoforms with extreme "
                            "variance often come from quantification "
                            "problems."),
                    Example("Variance of the two conditions",
                            draw_ratio,
                            "Both conditions have the same spread of "
                            "rho.",
                            "One condition is about three times noisier "
                            "than the other. Unequal variance between "
                            "conditions inflates false discoveries.",
                            "Look for a noisy sample, a batch or a "
                            "different tissue composition in the noisier "
                            "condition."))),
        Chapter("structure", MODULE_TITLES["structure"],
                "Hidden structure is a pattern, shared by many genes, "
                "that splits the samples of one condition into "
                "subgroups: an unrecorded batch effect (samples "
                "processed on two different days), sex, age or the "
                "mix of cell types in the tissue. Principal component "
                "analysis (PCA) summarises thousands of genes into a "
                "few axes; the first axis (PC1) is the direction in "
                "which the samples differ most. If the samples of one "
                "condition separate clearly along an axis, something "
                "other than the condition drives them. To tell a real "
                "axis from noise, diuQC shuffles the data many times "
                "and measures how strong the axes are by chance alone "
                "(the dashed line). Replicates always share some "
                "technical variation (RNA quality, depth), so in most "
                "reference partitions the first component sits a little "
                "above that line; the marks of the references show how "
                "far is normal.",
                "Principal components of the residuals within each "
                "condition, compared with the same components after "
                "permuting the samples (parallel analysis).", (
                    Example("Samples on the first two components",
                            draw_pca,
                            "The samples form one cloud: no subgroup "
                            "stands out clearly within the condition.",
                            "The samples split by lot along PC1: an "
                            "unrecorded factor separates them.",
                            "If a recorded covariate explains the "
                            "split, add it to design.tsv; if not, look "
                            "for the cause (extraction date, operator, "
                            "RNA quality)."),
                    Example("Strength of each component against "
                            "shuffled data", draw_scree,
                            "The first component rises a little above "
                            "the dashed line, about as much as in a "
                            "typical reference partition: ordinary "
                            "technical variation.",
                            "The first component rises far above the "
                            "dashed line and beyond the 95 % mark of "
                            "the references: real structure that the "
                            "condition does not explain.",
                            "Compare the first component with the marks "
                            "of the references; beyond the 95 % mark, "
                            "identify the hidden factor before the DIU "
                            "analysis."))),
        Chapter("outliers", MODULE_TITLES["outliers"],
                "An outlier sample disagrees with the other "
                "replicates of its condition in many genes at once, "
                "for example because of degraded RNA, a failed "
                "library, contamination or a swapped label. With few "
                "replicates, one bad sample is enough to create many "
                "false differences or to hide real ones.",
                "Samples that behave differently from the others of "
                "their condition. A sample is flagged when its residual "
                "variance is above Q3 + 1.5 IQR of all samples.", (
                    Example("Residuals of each sample", draw_rle,
                            "All boxes are centred on 0 and have the "
                            "same width.",
                            "One box is shifted and much wider: that "
                            "sample disagrees with its condition in many "
                            "units.",
                            "Inspect the sample (library, degradation, "
                            "label); the appendix repeats the metrics of "
                            "its condition without it."),
                    Example("Residual variance against library size",
                            draw_fence,
                            "Every sample lies below the fence, whatever "
                            "its library size.",
                            "One sample lies above the fence and is "
                            "flagged as an outlier.",
                            "If the outlier is also the shallowest "
                            "sample, its variance may only be sampling "
                            "noise; otherwise treat it as a suspect "
                            "sample."))),
        Chapter("genetic", MODULE_TITLES["genetic"],
                "In human or outbred samples, every individual "
                "carries different versions (alleles) of its genes, "
                "and some variants change how a gene is spliced "
                "(splicing QTLs). Within one condition, individuals "
                "with genotype AA may use an isoform mostly, AB half "
                "of the time and BB rarely, so the replicates form "
                "clusters by genotype instead of one cloud. DIU "
                "models assume one cloud per condition; this extra "
                "variation lowers their power and, if the genotypes "
                "are unbalanced between the conditions, can look like "
                "a change in usage.",
                "Units whose replicates split into separated clusters of "
                "usage, as a splicing QTL segregating among the "
                "individuals would produce.", (
                    Example("Usage of each unit across replicates",
                            draw_genetic,
                            "In every row the replicates share one "
                            "usage, with some spread around it.",
                            "In many rows the replicates fall into "
                            "separate clusters: the usage depends on the "
                            "genotype of the individual, not only on the "
                            "condition. Many such units make the "
                            "replicates disagree more than DIU models "
                            "expect.",
                            "Expect lower power in human or outbred "
                            "samples; a hidden batch or low depth can "
                            "give the same pattern, so read it with the "
                            "hidden structure section. If genotypes "
                            "are available, add them to design.tsv as "
                            "covariates; a paired design (the same "
                            "individuals in both conditions) also "
                            "removes this variation."),)),
        Chapter("quantifier", MODULE_TITLES["quantifier"],
                "A quantifier (Salmon, kallisto, Bambu, IsoQuant...) "
                "decides which isoform each read comes from. When two "
                "isoforms are almost identical, a read fits both and "
                "the software has to share it out, sometimes half and "
                "half. Then both isoforms get the same count in every "
                "sample (they are tied), and their usage is set by "
                "the software, not measured. A few ties happen by "
                "chance; many more than chance mean that the counts "
                "of those isoforms carry little real information.",
                "Signatures of the quantifier in the counts: tied "
                "isoforms, fractional counts and isoform classes.", (
                    Example("Counts of the tied pairs",
                            draw_tie_pairs,
                            "Most points scatter around the diagonal; "
                            "the few on it are low counts that matched "
                            "by chance.",
                            "Many points lie exactly on the diagonal, "
                            "also at high counts: the quantifier split "
                            "the ambiguous reads equally and the "
                            "isoforms cannot be told apart.",
                            "Consider merging tied isoforms or reviewing "
                            "the settings of the quantifier."),
                    Example("Tied genes against chance", draw_tie_share,
                            "The share of genes with a tied pair is "
                            "close to the share expected by chance "
                            "(pairs of isoforms of different genes, "
                            "which no quantifier ties).",
                            "Several times more genes are tied than "
                            "chance explains: the ties come from the "
                            "quantifier, not from the biology. The "
                            "check turns amber from three times the "
                            "chance rate when at least 5 % of the genes "
                            "are tied (dotted line).",
                            "Read the usage of tied isoforms with care; "
                            "a DIU method can call them only from the "
                            "way the software shared their reads."))),
        Chapter("calibration", MODULE_TITLES["calibration"],
                "A p-value says how surprising a difference would be "
                "if nothing were really changing. To see whether a "
                "simple test is fooled by this dataset, diuQC "
                "compares replicates of one condition with each "
                "other, split into two random halves. Nothing really "
                "differs between the halves, so in theory only 5 % of "
                "the p-values should fall below 0.05 and the "
                "histogram should be flat. In practice, biological "
                "replicates always differ a little more than a simple "
                "read-counting model expects, so almost every real "
                "dataset shows a peak near 0. The question is not "
                "whether there is a peak but whether it is taller "
                "than in other real datasets.",
                "Each condition is split in two at random many times and "
                "the halves are tested with the binomial model of diuQC. "
                "There is no real difference between the halves, so the "
                "p-values should be flat.", (
                    Example("p-values of the null splits", draw_null,
                            "A peak near 0 that reaches about the "
                            "typical mark: replicates differ as much as "
                            "in most real datasets, which the binomial "
                            "model does not include.",
                            "The peak rises well above the 95 % mark: "
                            "the halves of a condition differ more than "
                            "in nearly every reference dataset, so the "
                            "variance within the condition is unusually "
                            "large or heterogeneous.",
                            "Read it together with the variance, outlier "
                            "and hidden structure sections, which point "
                            "to the source."),)),
        Chapter("density", MODULE_TITLES["density"],
                "When two conditions are compared, most genes usually "
                "do not change their isoform usage. The z-score "
                "summarises, for each gene, how different the "
                "conditions are relative to the noise; if most genes "
                "do not change, the z-scores form a bell curve of "
                "width 1 (the null). Some DIU methods measure the "
                "width of this bell from the data itself (an "
                "empirical null). If a large share of genes really "
                "changes, or the noise is underestimated, the bell "
                "gets wider (sigma* > 1), and an empirical null then "
                "treats real changes as noise and hides them.",
                "The only module that looks at the difference between "
                "the conditions: the empirical null of the contrast and "
                "the share of units that do not change.", (
                    Example("z-scores of the contrast", draw_density,
                            "The bulk of the z-scores follows the "
                            "theoretical null (sigma* close to 1) and "
                            "most units do not change.",
                            "The null is much wider than theoretical "
                            "(sigma* > 1.5) and a large share of units "
                            "seems to change: either the signal is dense "
                            "or there is unmodelled variance.",
                            "An empirical null would absorb real changes "
                            "here; read the number of calls with "
                            "care."),
                    Example("Width of the null per depth stratum",
                            draw_strata,
                            "Every stratum stays near 1, well below the "
                            "red line, and most units do not change "
                            "(pi0 close to 1).",
                            "A stratum rises above the red line while "
                            "less than 70 % of its units look unchanged "
                            "(pi0 < 0.7): the dense-signal warning.",
                            "Prefer a method with a theoretical null "
                            "for this dataset, or check whether one "
                            "depth range carries unmodelled "
                            "variance."))),
    )

    return result


def status_table() -> str:
    """Table with the meaning of every status.

    Returns:
        The table.
    """
    meanings = {
        "red": "A fixed cut from the literature is crossed: the "
               "assumption behind the check does not hold.",
        "amber": "The value lies between the green and the red cut of "
                 "a check from the literature: look at it before "
                 "trusting the analysis.",
        "unusual": "No fixed cut exists; a group of metrics lies in the "
                   "5 % most extreme of the reference null partitions. "
                   "It describes the dataset, it does not predict "
                   "failure.",
        "green": "No fixed cut is crossed and no group of metrics lies "
                 "outside the usual range of the reference partitions.",
        "grey": "The module could not be computed (for example, too "
                "few replicates or no covariates).",
    }
    rows = "".join(f"<tr><td>{status_chip(s)}</td><td>{meanings[s]}</td>"
                   f"</tr>" for s in STATUS)
    result = (f"<table><thead><tr><th>Status</th><th>Meaning</th></tr>"
              f"</thead><tbody>{rows}</tbody></table>")

    return result


def reading_chapters(rng: np.random.Generator
                     ) -> list[tuple[str, str, str]]:
    """Chapters on how to read the findings, cuts and percentiles.

    Args:
        rng: Random generator.

    Returns:
        (anchor, title, body) of the three chapters.
    """
    tracks = [(50, "a typical value"), (98, "an unusually high value"),
              (2, "an unusually low value")]
    track_rows = "".join(
        f"<tr><td>{percentile_track([(p, COLOUR_A, False, 'A')])}</td>"
        f"<td>{label} (percentile {p})</td></tr>" for p, label in tracks)
    sections = [
        ("findings", "Findings and status",
         "<p class='note'>The report opens with one tile per module and "
          "a list of findings. Each finding says what is seen in your "
          "dataset (with the numbers), why it matters for a DIU analysis "
          "and what to do. The colour of a tile or a finding is its "
          "status:</p>" + status_table()),
        ("cuts", "Checks with fixed cuts",
         "<p class='note'>Only five checks have cuts, all from the "
          "literature or from the frozen DIU method: replicates in the "
          "smallest condition (3 is the minimum for false-discovery "
          "control, 7 or more is comfortable), association of each "
          "recorded covariate with the condition (Cramér's V), library "
          "size against the condition, number of outlier samples and "
          "the dense-signal warning. Every other metric has no cut and "
          "is shown with its percentile among the reference "
          "partitions.</p>"),
        ("percentiles", "Percentiles among the references",
         "<p class='note'>diuQC ran the same metrics on 810 null "
          "partitions of real and simulated datasets (550 for long reads, "
          "260 for short reads). The percentile of your dataset says "
          "how many of those partitions have a lower value. It shows "
          "where the dataset lies, not whether it passes: values in the "
          "shaded ends (5 % at each side) are unusual, and the report "
          "only raises a finding when a fair share of a group of "
          "metrics lies there.</p>"
        + "<div class='example'><div class='sim'>Simulated example</div>"
          "<h3>A metric among the reference partitions</h3>"
        + figure_html(draw_percentile(rng), "percentile example")
        + "<p class='note'>In the tables of the report the same "
          "information is drawn as a small track from 0 to 100, one dot "
          "per condition (black for all samples, a diamond for the "
          "contrast):</p><table><tbody>" + track_rows
        + "</tbody></table></div>"),
    ]
    result = sections

    return result


def example_html(example: Example, rng: np.random.Generator) -> str:
    """HTML of one simulated example.

    Args:
        example: Example.
        rng: Random generator.

    Returns:
        The example: figure, the two readings and what to do.
    """
    with plt.rc_context(STATIC_STYLE):
        image = figure_html(example.draw(rng), example.title)
    result = (
        f"<div class='example'><div class='sim'>Simulated example</div>"
        f"<h3>{html.escape(example.title)}</h3>{image}"
        f"<div class='pair'><div class='good'><span class='k'>✓ "
        f"{GOOD_LABEL}.</span> {html.escape(example.good)}</div>"
        f"<div class='bad'><span class='k'>✕ {BAD_LABEL}.</span> "
        f"{html.escape(example.bad)}</div></div>"
        f"<p class='todo'><b>What to do:</b> "
        f"{html.escape(example.action)}</p></div>")

    return result


@functools.lru_cache(maxsize=1)
def guide_chapters() -> tuple[tuple[str, str, str], ...]:
    """All chapters of the guide, drawn once per run.

    The figures are simulated with a fixed seed, so the page and the
    panels of the report share one rendering.

    Returns:
        (anchor, title, body) of every chapter, in reading order.
    """
    rng = np.random.default_rng(SEED)
    with plt.rc_context(STATIC_STYLE):
        parts = reading_chapters(rng)
        for chapter in chapters():
            examples = "".join(example_html(e, rng)
                               for e in chapter.examples)
            parts.append((chapter.anchor, chapter.title,
                          f"<div class='plain'><b>In plain words.</b> "
                          f"{html.escape(chapter.plain)}</div>"
                          f"<p class='note'>{html.escape(chapter.intro)}"
                          f"</p>{examples}"))
    result = tuple(parts)

    return result


def guide_page() -> str:
    """The complete reading guide as a page of its own.

    Returns:
        The HTML document.
    """
    parts = ["<h1>How to read a diuQC report</h1>",
             "<p class='lead'>Every section of the report has a "
             "<b>?</b> button that opens the same chapter of this guide. "
             "Each example shows, with simulated data, how the figure "
             "looks when the data behave as DIU methods expect (left) "
             "and when they do not (right).</p>"]
    parts += [f"<section id='{anchor}'>"
              + section_head(number, None, title, None) + body
              + "</section>" for number, (anchor, title, body)
              in enumerate(guide_chapters(), 1)]
    nav = [f"<a href='#{anchor}'>{title}</a>"
           for anchor, title, _ in guide_chapters()]
    nav.insert(3, "<div class='group'>Modules</div>")
    nav += ["<div class='group'>More</div>",
            "<a href='qc_report.html'>Back to the report</a>"]
    result = page("diuQC · reading guide", "".join(nav), "".join(parts),
                  ("qc_report.html", "Back to the report"))

    return result


def guide_panels() -> str:
    """The guide as panels hidden in the report, one per chapter.

    Each panel opens when the address points to its id (the
    question-mark buttons) and closes with its button, a click outside
    it or the Escape key, so it needs no other file.

    Returns:
        HTML of the panels.
    """
    panels = []
    for anchor, title, body in guide_chapters():
        links = "".join(
            f"<a href='#{PANEL_PREFIX}{other}'"
            f"{' class=on' if other == anchor else ''}>"
            f"{html.escape(name)}</a>"
            for other, name, _ in guide_chapters())
        panels.append(
            f"<div class='gpanel' id='{PANEL_PREFIX}{anchor}' "
            f"role='dialog' aria-label='{html.escape(title, quote=True)}'>"
            f"<a class='gback' href='#_' aria-label='Close'></a>"
            f"<div class='gbox'><div class='gbar'><b>Reading guide</b>"
            f"{links}<a class='gclose' href='#_'>✕ Close</a></div>"
            f"<h2>{html.escape(title)}</h2>{body}</div></div>")
    result = "".join(panels)

    return result


def write_guide(out_dir: Path) -> None:
    """Write the reading guide next to the report.

    Args:
        out_dir: Output folder.
    """
    write_text(out_dir / GUIDE_FILE, guide_page())
