"""
units.py

Binary usage units and their variance. A unit is one isoform against
the rest of its gene: its count y and the gene total t in every
sample. Isoforms are kept when their mean count is at least
``MIN_MEAN`` (the filter of the DIU benchmark), and only genes with two
or more kept isoforms enter. Units with a gene total of zero in some
sample are left out, since their proportion is undefined there.

The overdispersion rho of a unit is its moment estimate under a
beta-binomial, Var(y) = t p (1 - p) (1 + (t - 1) rho), from the Pearson
dispersion with n - 1 degrees of freedom, and the trend rho~(t) is the
median rho in bins of log depth (median-unbiased, as the dispersion
trend of edgeR). The standardised residual of a unit in a sample is
(y - t p) / sqrt(t p (1 - p) (1 + (t - 1) rho~)): near N(0, 1) when the
trend describes the unit, whatever its depth.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

# Smallest mean count over the samples to keep an isoform.
MIN_MEAN = 1.0
# Floor of the pooled proportion of a unit, away from 0 and 1.
PROP_FLOOR = 1e-3
# Largest number of depth bins of the rho trend and smallest units per
# bin.
TREND_BINS = 10
TREND_MIN_UNITS = 50


@dataclass
class Units:
    """Binary units of a set of samples.

    Attributes:
        y: Isoform counts, units x samples.
        t: Gene totals, units x samples (all > 0).
        transcripts: Transcript of every unit.
        genes: Gene of every unit.
        n_isoforms: Kept isoforms of the gene of every unit.
        samples: Sample of every column.
    """

    y: np.ndarray
    t: np.ndarray
    transcripts: np.ndarray
    genes: np.ndarray
    n_isoforms: np.ndarray
    samples: list[str]

    def __len__(self) -> int:
        """Number of units."""
        result = self.y.shape[0]

        return result

    def subset(self, columns: list[str]) -> "Units":
        """Same units on a subset of the samples.

        Args:
            columns: Samples to keep.

        Returns:
            The units with only those samples (rows unchanged).
        """
        index = [self.samples.index(s) for s in columns]
        result = Units(self.y[:, index], self.t[:, index],
                       self.transcripts, self.genes, self.n_isoforms,
                       list(columns))

        return result

    def take(self, rows: np.ndarray) -> "Units":
        """Subset of the units.

        Args:
            rows: Boolean mask or indices of the units to keep.

        Returns:
            The kept units, with all the samples.
        """
        result = Units(self.y[rows], self.t[rows], self.transcripts[rows],
                       self.genes[rows], self.n_isoforms[rows],
                       self.samples)

        return result


def build_units(counts: pd.DataFrame, gene_of: pd.Series) -> Units:
    """Binary units of the kept isoforms.

    Args:
        counts: Transcript counts, transcripts x samples.
        gene_of: Gene of every transcript (index = transcript).

    Returns:
        The units, for genes with at least two kept isoforms and a
        positive total in every sample.
    """
    sub = counts[counts.mean(axis=1) >= MIN_MEAN]
    genes = gene_of.reindex(sub.index).to_numpy()
    codes, uniques = pd.factorize(genes)
    n_kept = np.bincount(codes, minlength=len(uniques))[codes]
    sub = sub[n_kept >= 2]
    genes = genes[n_kept >= 2]
    n_kept = n_kept[n_kept >= 2]
    totals = sub.groupby(genes).transform("sum")
    y = sub.to_numpy(float)
    t = totals.to_numpy(float)
    ok = (t > 0).all(axis=1)
    result = Units(y[ok], t[ok], sub.index.to_numpy()[ok], genes[ok],
                   n_kept[ok], list(counts.columns))

    return result


def pooled_proportion(units: Units) -> np.ndarray:
    """Pooled proportion of every unit, kept away from 0 and 1.

    Args:
        units: Binary units.

    Returns:
        Sum of y over sum of t, clipped to [PROP_FLOOR, 1 - PROP_FLOOR].
    """
    result = np.clip(units.y.sum(axis=1) / units.t.sum(axis=1),
                     PROP_FLOOR, 1 - PROP_FLOOR)

    return result


def dispersion_ratio(units: Units) -> np.ndarray:
    """Pearson dispersion of every unit, 1 + (t - 1) rho on average.

    The sum of the squared Pearson residuals is divided by n - 1, since
    the pooled proportion is estimated from the same samples.

    Args:
        units: Binary units.

    Returns:
        Dispersion ratio of every unit.
    """
    p_bar = pooled_proportion(units)[:, None]
    binom_var = units.t * p_bar * (1 - p_bar)
    squares = (units.y - units.t * p_bar) ** 2 / binom_var
    result = squares.sum(axis=1) / (units.y.shape[1] - 1)

    return result


def rho_moments(units: Units) -> np.ndarray:
    """Moment estimate of the usage overdispersion of every unit.

    Args:
        units: Binary units.

    Returns:
        rho of every unit (can be negative by noise).
    """
    result = (dispersion_ratio(units) - 1) / np.maximum(
        units.t.mean(axis=1) - 1, 1.0)

    return result


def rho_trend(mean_t: np.ndarray, rho: np.ndarray) -> np.ndarray:
    """Trend of rho against depth, floored at 0.

    Args:
        mean_t: Mean gene total of every unit.
        rho: Moment rho of every unit.

    Returns:
        Trended rho of every unit: the median rho of depth bins,
        interpolated on log depth.
    """
    n_bins = int(max(1, min(TREND_BINS, len(rho) // TREND_MIN_UNITS)))
    log_t = np.log(mean_t)
    bins = pd.qcut(log_t, n_bins, labels=False, duplicates="drop")
    centres = []
    medians = []
    for label in np.unique(bins):
        member = bins == label
        centres.append(np.median(log_t[member]))
        medians.append(max(float(np.median(rho[member])), 0.0))
    result = np.interp(log_t, centres, medians)

    return result


def standardized_residuals(units: Units, trend: np.ndarray
                           ) -> np.ndarray:
    """Residuals of the units scaled by their beta-binomial variance.

    Args:
        units: Binary units.
        trend: Trended rho of every unit.

    Returns:
        Residuals, units x samples.
    """
    p_bar = pooled_proportion(units)[:, None]
    inflation = 1 + (units.t - 1) * trend[:, None]
    variance = units.t * p_bar * (1 - p_bar) * inflation
    result = (units.y - units.t * p_bar) / np.sqrt(variance)

    return result


def one_unit_per_gene(genes: np.ndarray, seed: int) -> np.ndarray:
    """Pick one unit per gene at random.

    The units of a two-isoform gene are mirror images, so tests and
    p-value histograms keep one unit per gene.

    Args:
        genes: Gene of every unit.
        seed: Seed of the choice.

    Returns:
        Boolean mask of the chosen units.
    """
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(genes))
    first = pd.Series(genes[order]).duplicated().to_numpy()
    result = np.zeros(len(genes), dtype=bool)
    result[order[~first]] = True

    return result


@dataclass
class GroupFit:
    """Variance fit of the units of one set of samples.

    Attributes:
        units: Binary units.
        rho: Moment rho of every unit.
        mean_t: Mean gene total of every unit.
        trend: Trended rho of every unit.
        resid: Standardised residuals, units x samples.
    """

    units: Units
    rho: np.ndarray
    mean_t: np.ndarray
    trend: np.ndarray
    resid: np.ndarray


def fit_group(units: Units) -> GroupFit:
    """Moment rho, its trend and the residuals of a set of units.

    Args:
        units: Binary units of the samples of one group.

    Returns:
        The fit.
    """
    rho = rho_moments(units)
    mean_t = units.t.mean(axis=1)
    # The median of a dispersion ratio lies below its mean (a scaled
    # chi-square with n - 1 degrees of freedom), so the ratios are
    # rescaled before the median trend to keep the trend unbiased.
    dof = units.y.shape[1] - 1
    shrink = stats.chi2.median(dof) / dof
    depth = np.maximum(mean_t - 1, 1.0)
    trend = rho_trend(mean_t, ((rho * depth + 1) / shrink - 1) / depth)
    result = GroupFit(units, rho, mean_t, trend,
                      standardized_residuals(units, trend))

    return result


def usage_z(units: Units, first: np.ndarray, trend: np.ndarray
            ) -> np.ndarray:
    """Z statistic of the usage difference between two sets of samples.

    The proportion of each set is its summed isoform count over its
    summed gene total, with the beta-binomial variance of the trended
    rho, so the test is calibrated when the trend describes the units.

    Args:
        units: Binary units.
        first: Boolean mask of the samples of the first set (the rest
            form the second).
        trend: Trended rho of every unit.

    Returns:
        z of every unit (first minus second).
    """
    p_bar = pooled_proportion(units)
    weight = units.t * (1 + (units.t - 1) * trend[:, None])
    parts = []
    for mask in (first, ~first):
        total = units.t[:, mask].sum(axis=1)
        prop = units.y[:, mask].sum(axis=1) / total
        var = p_bar * (1 - p_bar) * weight[:, mask].sum(axis=1) / total ** 2
        parts.append((prop, var))
    result = (parts[0][0] - parts[1][0]) / np.sqrt(parts[0][1]
                                                   + parts[1][1])

    return result
