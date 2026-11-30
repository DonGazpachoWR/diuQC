"""
design.py

Design module of diuqc: replicates per condition, association of every
covariate with the condition and confounding of the library size with
the condition. With fewer than three replicates no DIU method controls
the FDR (Soneson and Delorenzi 2013), and below seven DESeq2 does not
replace outliers, so one sample can drive a call. Correcting for a
covariate that is unbalanced between conditions can create differences
of its own (Nygaard et al. 2016).

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
import pandas as pd
from scipy import stats

from diuqc.features import feature
from diuqc.io import Dataset

# Name of the module in the output.
MODULE = "design"
# Smallest number of distinct values of a numeric covariate (fewer are
# taken as categories).
NUMERIC_MIN_LEVELS = 6
# Association above which the warning of Nygaard et al. is added.
NYGAARD_ASSOCIATION = 0.3


def cramer_v(first: pd.Series, second: pd.Series) -> float:
    """Cramér's V between two categorical variables.

    Args:
        first: First variable.
        second: Second variable, same index.

    Returns:
        V in [0, 1] (0 when one variable has a single level).
    """
    table = pd.crosstab(first, second).to_numpy()
    result = 0.0
    if min(table.shape) > 1:
        chi2 = stats.chi2_contingency(table, correction=False)[0]
        result = float(np.sqrt(chi2 / (table.sum()
                                       * (min(table.shape) - 1))))

    return result


def correlation_ratio(values: pd.Series, groups: pd.Series) -> float:
    """Correlation ratio (eta) of a numeric variable on a factor.

    Args:
        values: Numeric variable.
        groups: Factor, same index.

    Returns:
        eta in [0, 1].
    """
    total = ((values - values.mean()) ** 2).sum()
    means = values.groupby(groups).transform("mean")
    between = ((means - values.mean()) ** 2).sum()
    result = float(np.sqrt(between / total)) if total > 0 else 0.0

    return result


def covariate_association(design: pd.DataFrame, covariate: str) -> dict:
    """Association of one covariate with the condition.

    Args:
        design: Design, one row per sample.
        covariate: Column of the covariate.

    Returns:
        The metric row ``cramer_v:<covariate>``.
    """
    column = design[covariate].replace("", np.nan)
    present = column.notna()
    numeric = pd.to_numeric(column[present], errors="coerce")
    condition = design.loc[present, "condition"]
    is_numeric = (numeric.notna().all()
                  and numeric.nunique() >= NUMERIC_MIN_LEVELS)
    # A category with one level per sample names the samples (e.g. the
    # donor of every sample) and is always fully associated.
    is_identifier = (not is_numeric
                     and column[present].nunique() == int(present.sum()))
    if is_numeric:
        value = correlation_ratio(numeric, condition)
        how = "correlation ratio (numeric covariate)"
    elif is_identifier:
        value = np.nan
        how = "not evaluable (one level per sample): association"
    else:
        value = cramer_v(column[present], condition)
        how = "Cramér's V"
    reason = f"{how} with the condition on {int(present.sum())} samples"
    if value > NYGAARD_ASSOCIATION:
        reason += ("; correcting for an unbalanced covariate can create "
                   "false differences (Nygaard et al. 2016)")
    result = feature(MODULE, f"cramer_v:{covariate}", "dataset", value,
                     reason)

    return result


def depth_confounding(dataset: Dataset, contrast: tuple[str, str] | None
                      ) -> dict:
    """Difference of library size between the two conditions.

    Args:
        dataset: Input dataset.
        contrast: The two conditions compared, or None.

    Returns:
        The metric row ``depth_confounding``: the absolute rank-biserial
        correlation of the library sizes with the condition.
    """
    if contrast is None:
        row = feature(MODULE, "depth_confounding", "contrast", None,
                      "needs two conditions or --contrast")
    else:
        totals = dataset.counts.sum(axis=0)
        condition = dataset.design["condition"]
        first = totals[condition == contrast[0]].to_numpy()
        second = totals[condition == contrast[1]].to_numpy()
        test = stats.mannwhitneyu(first, second)
        value = abs(2 * test.statistic / (len(first) * len(second)) - 1)
        row = feature(MODULE, "depth_confounding", "contrast", value,
                      f"rank-biserial |r| of library size, Mann-Whitney "
                      f"p = {test.pvalue:.3g}")
    result = row

    return result


def run(dataset: Dataset, contrast: tuple[str, str] | None
        ) -> list[dict]:
    """All the metrics of the design module.

    Args:
        dataset: Input dataset.
        contrast: The two conditions compared, or None.

    Returns:
        Metric rows.
    """
    sizes = dataset.design["condition"].value_counts().sort_index()
    detail = ", ".join(f"{c}: {n}" for c, n in sizes.items())
    rows = [feature(MODULE, "replicates_min", "dataset",
                    int(sizes.min()), f"replicates per condition: "
                    f"{detail}")]
    rows += [covariate_association(dataset.design, c)
             for c in dataset.covariates]
    rows.append(depth_confounding(dataset, contrast))
    result = rows

    return result
