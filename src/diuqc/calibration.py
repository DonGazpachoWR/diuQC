"""
calibration.py

Calibration module of diuQC: null splits within each condition
(González and Joly 2013). The replicates of one condition are split
into two halves that differ in nothing, every unit is tested with the
beta-binomial z test of the rho trend (``units.usage_z``), and the
share of p-values below 0.05 is compared with 0.05. The binomial test
of Breheny et al. (2018) on the first bin of the histogram tells
whether the excess is more than noise. One unit per gene enters, since
the two units of a two-isoform gene are the same test. With fewer than
``MIN_REPLICATES`` replicates the halves are too small.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import itertools

import numpy as np
from scipy import special, stats

from diuqc.features import feature, group_scope
from diuqc.units import GroupFit, one_unit_per_gene, usage_z

# Name of the module in the output.
MODULE = "calibration"
# Smallest number of replicates of a condition.
MIN_REPLICATES = 4
# Largest number of null splits per condition.
MAX_SPLITS = 10
# Width of the first bin of the p-value histogram.
FIRST_BIN = 0.05
# Seed of the choice of splits and units.
SPLIT_SEED = 11


def null_splits(n: int) -> list[np.ndarray]:
    """Balanced splits of n samples, without mirror images.

    Args:
        n: Number of samples.

    Returns:
        Up to ``MAX_SPLITS`` boolean masks of the first half.
    """
    half = n // 2
    combos = [c for c in itertools.combinations(range(n), half)
              if n % 2 or 0 in c]
    rng = np.random.default_rng(SPLIT_SEED)
    chosen = rng.permutation(len(combos))[:MAX_SPLITS]
    masks = []
    for index in chosen:
        mask = np.zeros(n, dtype=bool)
        mask[list(combos[index])] = True
        masks.append(mask)
    result = masks

    return result


def group_rows(fit: GroupFit, condition: str
               ) -> tuple[list[dict], np.ndarray | None]:
    """Null-split calibration of one condition.

    Args:
        fit: Variance fit of the condition.
        condition: Condition.

    Returns:
        Row ``null_excess`` (share of p < 0.05 over 0.05, mean over the
        splits) and the pooled p-values of the splits (None when not
        computed).
    """
    scope = group_scope(condition)
    n = fit.units.y.shape[1]
    p_all = None
    if n < MIN_REPLICATES:
        row = feature(MODULE, "null_excess", scope, None,
                      f"{n} replicates; null splits need at least "
                      f"{MIN_REPLICATES}")
    else:
        keep = one_unit_per_gene(fit.units.genes, SPLIT_SEED)
        ratios = []
        breheny = []
        pooled = []
        for mask in null_splits(n):
            z = usage_z(fit.units.take(keep), mask,
                        fit.trend[keep])
            p = 2 * special.ndtr(-np.abs(z))
            hits = int((p < FIRST_BIN).sum())
            ratios.append(hits / (len(p) * FIRST_BIN))
            breheny.append(stats.binomtest(hits, len(p), FIRST_BIN,
                                           "greater").pvalue)
            pooled.append(p)
        p_all = np.concatenate(pooled)
        significant = int(np.sum(np.array(breheny) < 0.05))
        row = feature(MODULE, "null_excess", scope, np.mean(ratios),
                      f"{len(ratios)} null splits of {n} replicates; "
                      f"Breheny binomial test p < 0.05 in {significant} "
                      f"(median p = {np.median(breheny):.2g})")
    result = ([row], p_all)

    return result

