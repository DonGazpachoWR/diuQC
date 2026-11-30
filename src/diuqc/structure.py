"""
structure.py

Hidden-structure module of diuQC, within each condition so that the
contrast plays no part. The standardised residuals of the units are
decomposed by principal components (samples as variables); a shared
factor such as a hidden batch shows as a first component that carries
more variance than after permuting the samples of every unit. The
number of components above the permutation null is the parallel
analysis of Horn (1965), as the "be" method of sva. With covariates,
the share of the residual variance of the units that every covariate
explains within the condition is compared with the share it explains
after permuting its labels (in the spirit of variancePartition).

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
import pandas as pd

from diuqc.features import feature, group_scope
from diuqc.units import GroupFit

# Name of the module in the output.
MODULE = "structure"
# Permutations of the parallel analysis and of the covariate labels.
N_PERMUTATIONS = 20
# Quantile of the permuted eigenvalues a component must exceed.
NULL_QUANTILE = 0.95
# Seed of the permutations.
PERM_SEED = 1
# Smallest number of samples for the PCA.
MIN_SAMPLES = 3


def scaled_rows(resid: np.ndarray) -> np.ndarray:
    """Centre and scale every unit of a residual matrix.

    Args:
        resid: Residuals, units x samples.

    Returns:
        Rows with mean 0 and standard deviation 1 (constant rows are
        left out).
    """
    centred = resid - resid.mean(axis=1, keepdims=True)
    scale = centred.std(axis=1, keepdims=True)
    keep = scale[:, 0] > 0
    result = centred[keep] / scale[keep]

    return result


def variance_shares(matrix: np.ndarray) -> np.ndarray:
    """Share of the variance carried by every principal component.

    Args:
        matrix: Centred matrix, units x samples.

    Returns:
        Shares in decreasing order.
    """
    values = np.linalg.svd(matrix, compute_uv=False) ** 2
    result = values / values.sum()

    return result


def pca(resid: np.ndarray) -> dict:
    """Principal components of the residuals and the permutation null.

    Args:
        resid: Residuals of one condition, units x samples.

    Returns:
        ``shares`` (observed), ``null`` (permutations x components),
        ``scores`` (samples x first two components), ``pc1_excess``
        and ``n_pcs`` (leading components above the null quantile).
    """
    matrix = scaled_rows(resid)
    _, values, vt = np.linalg.svd(matrix, full_matrices=False)
    shares = values ** 2 / (values ** 2).sum()
    rng = np.random.default_rng(PERM_SEED)
    null = np.array([variance_shares(rng.permuted(matrix, axis=1))
                     for _ in range(N_PERMUTATIONS)])
    limit = np.quantile(null, NULL_QUANTILE, axis=0)
    above = shares > limit
    n_pcs = int(np.argmin(above)) if not above.all() else len(above)
    result = {"shares": shares, "null": null,
              "scores": (vt[:2] * values[:2, None]).T,
              "pc1_excess": float(shares[0] / null[:, 0].mean()),
              "n_pcs": n_pcs}

    return result


def explained_share(resid: np.ndarray, labels: np.ndarray) -> float:
    """Median share of the unit variance explained by a factor.

    Args:
        resid: Residuals, units x samples.
        labels: Level of every sample.

    Returns:
        Median over the units of the R^2 of a one-way analysis of
        variance.
    """
    centred = resid - resid.mean(axis=1, keepdims=True)
    total = (centred ** 2).sum(axis=1)
    codes = pd.factorize(labels)[0]
    fitted = np.zeros_like(centred)
    for code in np.unique(codes):
        member = codes == code
        fitted[:, member] = centred[:, member].mean(axis=1,
                                                    keepdims=True)
    ok = total > 0
    result = float(np.median((fitted[ok] ** 2).sum(axis=1) / total[ok]))

    return result


def covariate_row(fit: GroupFit, values: pd.Series, covariate: str,
                  scope: str) -> dict:
    """Excess variance explained by one covariate within a condition.

    Args:
        fit: Variance fit of the condition.
        values: Covariate of the samples of the condition.
        covariate: Name of the covariate.
        scope: Scope label.

    Returns:
        Row ``cov_excess_r2:<covariate>``: median R^2 minus its mean
        after permuting the labels.
    """
    present = values.replace("", np.nan).notna().to_numpy()
    labels = values.to_numpy()[present]
    metric = f"cov_excess_r2:{covariate}"
    if len(set(labels)) < 2 or present.sum() < MIN_SAMPLES:
        row = feature(MODULE, metric, scope, None,
                      "the covariate is constant within the condition")
    elif len(set(labels)) == present.sum():
        row = feature(MODULE, metric, scope, None,
                      "every sample has its own level")
    else:
        resid = fit.resid[:, present]
        observed = explained_share(resid, labels)
        rng = np.random.default_rng(PERM_SEED)
        null = np.mean([explained_share(resid, rng.permutation(labels))
                        for _ in range(N_PERMUTATIONS)])
        row = feature(MODULE, metric, scope, observed - null,
                      f"median R^2 {observed:.3f} against {null:.3f} "
                      f"with permuted labels")
    result = row

    return result


def group_rows(fit: GroupFit, condition: str, covariates: pd.DataFrame,
               without: list[str] | None = None
               ) -> tuple[list[dict], dict | None]:
    """Hidden-structure metrics of one condition.

    Args:
        fit: Variance fit of the condition.
        condition: Condition.
        covariates: Covariates of the samples of the condition (no
            columns when the design has none).
        without: Samples left out of the fit, if any.

    Returns:
        Rows ``pc1_excess``, ``n_pcs`` and ``cov_excess_r2:<cov>``,
        and the PCA (None with fewer than ``MIN_SAMPLES`` samples).
    """
    scope = group_scope(condition, without)
    decomposition = None
    if fit.resid.shape[1] < MIN_SAMPLES:
        rows = [feature(MODULE, name, scope, None,
                        f"needs at least {MIN_SAMPLES} samples")
                for name in ("pc1_excess", "n_pcs")]
    else:
        decomposition = pca(fit.resid)
        rows = [feature(MODULE, "pc1_excess", scope,
                        decomposition["pc1_excess"],
                        f"first component carries "
                        f"{decomposition['shares'][0]:.1%} of the "
                        f"residual variance (1 = as after permuting)"),
                feature(MODULE, "n_pcs", scope, decomposition["n_pcs"],
                        f"components above the {NULL_QUANTILE:.0%} "
                        f"quantile of {N_PERMUTATIONS} permutations")]
    if covariates.shape[1] == 0:
        rows.append(feature(MODULE, "cov_excess_r2", scope, None,
                            "no covariates in design.tsv"))
    rows += [covariate_row(fit, covariates[c], c, scope)
             for c in covariates.columns]
    result = (rows, decomposition)

    return result
