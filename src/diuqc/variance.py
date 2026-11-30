"""
variance.py

Variance module of diuqc: the overdispersion rho of the usage per depth
tercile (median, upper quantiles and tail, which the variance prior of
a DIU method has to follow), per number of isoforms and dominance of
the gene (Soneson et al. 2016), the share of units whose dispersion
does not fit the trend (the goodness-of-fit test of edgeR, Holm at
0.1), the ratio of rho between conditions (Soneson and Delorenzi 2013)
and, with bootstrap replicates, the inferential relative variance
(InfRV, Zhu et al. 2019) and the read-to-transcript overdispersion
(Baldoni et al. 2024).

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
import pandas as pd
from scipy import stats

from diuqc.features import feature, group_scope
from diuqc.io import Dataset
from diuqc.units import GroupFit, Units, pooled_proportion

# Name of the module in the output.
MODULE = "variance"
# Quantiles of rho reported per depth tercile.
RHO_QUANTILES = (0.5, 0.9, 0.99)
# Holm level of the dispersion outliers (edgeR gof).
GOF_LEVEL = 0.1
# Pooled proportion above which a gene is dominated by one isoform.
DOMINANT_PROP = 0.8
# Floor of rho in the ratio between conditions.
RHO_RATIO_FLOOR = 1e-4
# Pseudocount and offset of InfRV (Zhu et al. 2019).
INFRV_PSEUDO = 5.0
INFRV_OFFSET = 0.01


def holm_reject(p_values: np.ndarray, level: float) -> np.ndarray:
    """Holm step-down rejections.

    Args:
        p_values: P-values.
        level: Family-wise level.

    Returns:
        Boolean mask of the rejected hypotheses.
    """
    m = len(p_values)
    order = np.argsort(p_values)
    limits = level / (m - np.arange(m))
    passed = p_values[order] <= limits
    # Holm stops at the first hypothesis that is not rejected.
    n_reject = int(np.argmin(passed)) if not passed.all() else m
    result = np.zeros(m, dtype=bool)
    result[order[:n_reject]] = True

    return result


def dispersion_outliers(fit: GroupFit) -> np.ndarray:
    """Units whose variance does not fit the rho trend.

    The sum of the squared standardised residuals of a unit is near a
    chi-square with n - 1 degrees of freedom when the trend describes
    it.

    Args:
        fit: Variance fit of one condition.

    Returns:
        Boolean mask of the outlying units (Holm at ``GOF_LEVEL``).
    """
    n = fit.resid.shape[1]
    statistic = (fit.resid ** 2).sum(axis=1)
    p_values = stats.chi2.sf(statistic, df=n - 1)
    result = holm_reject(p_values, GOF_LEVEL)

    return result


def dominated_genes(units: Units) -> np.ndarray:
    """Whether the gene of every unit is dominated by one isoform.

    Args:
        units: Binary units.

    Returns:
        Boolean per unit: the largest pooled proportion of the isoforms
        of its gene is at least ``DOMINANT_PROP``.
    """
    p_bar = pd.Series(pooled_proportion(units))
    largest = p_bar.groupby(units.genes).transform("max")
    result = (largest >= DOMINANT_PROP).to_numpy()

    return result


def stratum_rows(fit: GroupFit, scope: str) -> list[dict]:
    """Upper quantile of rho per number of isoforms and dominance.

    Args:
        fit: Variance fit of one condition.
        scope: Scope label.

    Returns:
        Rows ``rho_q90_k2``, ``rho_q90_k3to5``, ``rho_q90_k6plus``,
        ``rho_q90_dominant`` and ``rho_q90_balanced``.
    """
    k = fit.units.n_isoforms
    dominant = dominated_genes(fit.units)
    strata = {"k2": k == 2, "k3to5": (k >= 3) & (k <= 5),
              "k6plus": k >= 6, "dominant": dominant,
              "balanced": ~dominant}
    rows = []
    for name, member in strata.items():
        value = (float(np.quantile(fit.rho[member], 0.9))
                 if member.sum() >= 10 else None)
        reason = (f"{int(member.sum())} units" if value is not None
                  else "fewer than 10 units in the stratum")
        rows.append(feature(MODULE, f"rho_q90_{name}", scope, value,
                            reason))
    result = rows

    return result


def group_rows(fit: GroupFit, condition: str,
               without: list[str] | None = None) -> list[dict]:
    """Variance metrics of one condition.

    Args:
        fit: Variance fit of the condition.
        condition: Condition.
        without: Samples left out of the fit, if any.

    Returns:
        Rows of rho per depth tercile (``rho_q50_d0`` ...
        ``rho_tail_d2``), per stratum and ``disp_outlier_share``.
    """
    scope = group_scope(condition, without)
    terciles = pd.qcut(fit.mean_t, 3, labels=False, duplicates="drop")
    rows = []
    for tercile in np.unique(terciles):
        member = terciles == tercile
        values = np.quantile(fit.rho[member], RHO_QUANTILES)
        low, high = fit.mean_t[member].min(), fit.mean_t[member].max()
        reason = (f"{int(member.sum())} units, depth {low:.0f}-"
                  f"{high:.0f}")
        for level, value in zip(RHO_QUANTILES, values, strict=True):
            rows.append(feature(MODULE, f"rho_q{int(level * 100)}_d"
                                f"{tercile}", scope, value, reason))
        rows.append(feature(MODULE, f"rho_tail_d{tercile}", scope,
                            values[-1] / max(values[0], 1e-6),
                            "q99 / q50 of rho: spread of the variance "
                            "between units"))
    rows += stratum_rows(fit, scope)
    outliers = dispersion_outliers(fit)
    rows.append(feature(MODULE, "disp_outlier_share", scope,
                        outliers.mean(), f"{int(outliers.sum())} units "
                        f"off the rho trend (Holm {GOF_LEVEL})"))
    result = rows

    return result


def rho_ratio(fits: dict[str, GroupFit], contrast: tuple[str, str] | None
              ) -> dict:
    """Ratio of the upper quantile of rho between the two conditions.

    Args:
        fits: Variance fit of every condition.
        contrast: The two conditions compared, or None.

    Returns:
        Row ``rho_ratio`` (larger over smaller q90, >= 1).
    """
    if contrast is None:
        row = feature(MODULE, "rho_ratio", "contrast", None,
                      "needs two conditions or --contrast")
    else:
        q90 = {c: max(float(np.quantile(fits[c].rho, 0.9)),
                      RHO_RATIO_FLOOR) for c in contrast}
        value = max(q90.values()) / min(q90.values())
        detail = ", ".join(f"{c}: {v:.3g}" for c, v in q90.items())
        row = feature(MODULE, "rho_ratio", "contrast", value,
                      f"q90 of rho {detail}; unequal variance between "
                      f"conditions inflates the FDR (Soneson and "
                      f"Delorenzi 2013)")
    result = row

    return result


def bootstrap_rows(dataset: Dataset, transcripts: np.ndarray
                   ) -> list[dict]:
    """Quantification uncertainty from bootstrap replicates.

    Args:
        dataset: Input dataset.
        transcripts: Transcripts of the units of all samples.

    Returns:
        Rows ``infrv_q50`` and ``rta_q50`` (medians over the units).
    """
    if dataset.bootstraps is None:
        rows = [feature(MODULE, name, "dataset", None,
                        "needs bootstrap or Gibbs replicates")
                for name in ("infrv_q50", "rta_q50")]
    else:
        infrv = []
        squares = np.zeros(len(transcripts))
        dof = 0
        for table in dataset.bootstraps.values():
            values = table.loc[transcripts].to_numpy()
            mean = values.mean(axis=1)
            var = values.var(axis=1, ddof=1)
            infrv.append(np.maximum(var - mean, 0) / (mean + INFRV_PSEUDO)
                         + INFRV_OFFSET)
            with np.errstate(divide="ignore", invalid="ignore"):
                squares += np.where(mean > 0, var / mean, 0.0) * (
                    values.shape[1] - 1)
            dof += values.shape[1] - 1
        rows = [feature(MODULE, "infrv_q50", "dataset",
                        float(np.median(np.mean(infrv, axis=0))),
                        "median InfRV of the units (Zhu et al. 2019)"),
                feature(MODULE, "rta_q50", "dataset",
                        float(np.median(squares / dof)),
                        "median read-to-transcript overdispersion of the "
                        "units (Baldoni et al. 2024)")]
    result = rows

    return result


def run(dataset: Dataset, fits: dict[str, GroupFit],
        contrast: tuple[str, str] | None, transcripts: np.ndarray
        ) -> list[dict]:
    """All the metrics of the variance module.

    Args:
        dataset: Input dataset.
        fits: Variance fit of every condition.
        contrast: The two conditions compared, or None.
        transcripts: Transcripts of the units of all samples.

    Returns:
        Metric rows.
    """
    rows = []
    for condition, fit in fits.items():
        rows += group_rows(fit, condition)
    rows.append(rho_ratio(fits, contrast))
    rows += bootstrap_rows(dataset, transcripts)
    result = rows

    return result
