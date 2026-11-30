"""
outliers.py

Outlier module of diuqc. Per unit: the share of the squared residuals
of a unit carried by its most extreme sample, among the units of
highest rho (``loo_top``) and as the share of units where one sample
carries more than half (``outlier_share``). Per sample: the mean
squared standardised residual (a variance, near 1 for a sample that
behaves as the others, close to the sample weights of limma's
arrayWeights) and the relative log expression of the residuals (RLE,
Gandolfo and Speed 2018). A sample is flagged when its variance is
above the upper fence Q3 + 1.5 IQR of all the samples, as in
arrayQualityMetrics, and the correlation of the variance with the
library size tells whether the outliers follow depth (FRASER 2.0).

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
import pandas as pd
from scipy import stats

from diuqc.features import feature, group_scope
from diuqc.units import GroupFit

# Name of the module in the output.
MODULE = "outliers"
# Share of the squared residuals above which one sample dominates.
OUTLIER_SHARE = 0.5
# Quantile of rho that defines the units of highest rho.
TOP_RHO = 0.9
# Width of the fence in interquartile ranges.
FENCE_IQR = 1.5
# Quantiles of the RLE kept per sample for the box plots.
RLE_QUANTILES = (0.05, 0.25, 0.5, 0.75, 0.95)


def group_rows(fit: GroupFit, condition: str,
               without: list[str] | None = None) -> list[dict]:
    """Single-sample dominance of the units of one condition.

    Args:
        fit: Variance fit of the condition.
        condition: Condition.
        without: Samples left out of the fit, if any.

    Returns:
        Rows ``loo_top`` and ``outlier_share``.
    """
    scope = group_scope(condition, without)
    squares = fit.resid ** 2
    share = squares.max(axis=1) / np.maximum(squares.sum(axis=1), 1e-300)
    top = fit.rho >= np.quantile(fit.rho, TOP_RHO)
    n = fit.resid.shape[1]
    result = [feature(MODULE, "loo_top", scope, share[top].mean(),
                      f"mean share of the most extreme sample in the "
                      f"top decile of rho (1 / n = {1 / n:.2f})"),
              feature(MODULE, "outlier_share", scope,
                      (share > OUTLIER_SHARE).mean(),
                      f"units where one sample carries more than "
                      f"{OUTLIER_SHARE:.0%} of the squared residuals")]

    return result


def sample_stats(fits: dict[str, GroupFit]) -> pd.DataFrame:
    """Residual variance and RLE of every sample.

    Args:
        fits: Variance fit of every condition.

    Returns:
        One row per sample with ``variance``, ``rle_q5`` ...
        ``rle_q95`` and ``rle_iqr``.
    """
    rows = []
    for fit in fits.values():
        rle = fit.resid - np.median(fit.resid, axis=1, keepdims=True)
        variance = (fit.resid ** 2).mean(axis=0)
        quantiles = np.quantile(rle, RLE_QUANTILES, axis=0)
        for j, sample in enumerate(fit.units.samples):
            row = {"sample": sample, "variance": variance[j]}
            for level, values in zip(RLE_QUANTILES, quantiles,
                                     strict=True):
                row[f"rle_q{int(level * 100)}"] = values[j]
            row["rle_iqr"] = row["rle_q75"] - row["rle_q25"]
            rows.append(row)
    result = pd.DataFrame(rows).set_index("sample")

    return result


def flag_samples(table: pd.DataFrame, totals: pd.Series
                 ) -> tuple[list[dict], pd.DataFrame]:
    """Samples above the upper fence of the residual variance.

    Args:
        table: Output of ``sample_stats``.
        totals: Library size of every sample.

    Returns:
        Rows ``n_outlier_samples`` and ``outlier_depth_corr``, and the
        table with ``fence`` and ``outlier`` added.
    """
    q1, q3 = np.quantile(table["variance"], (0.25, 0.75))
    fence = q3 + FENCE_IQR * (q3 - q1)
    table = table.assign(fence=fence,
                         outlier=table["variance"] > fence)
    names = table.index[table["outlier"]].to_list()
    reason = (f"residual variance above Q3 + {FENCE_IQR} IQR = "
              f"{fence:.2f}: " + (", ".join(names) if names else "none"))
    corr = stats.spearmanr(table["variance"],
                           np.log(totals.reindex(table.index))).statistic
    result = ([feature(MODULE, "n_outlier_samples", "dataset",
                       len(names), reason),
               feature(MODULE, "outlier_depth_corr", "dataset", corr,
                       "Spearman correlation of the residual variance "
                       "with the library size")], table)

    return result
