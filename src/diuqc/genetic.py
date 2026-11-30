"""
genetic.py

Genetic-effect module of diuQC. A splicing QTL that segregates among
the replicates of a condition splits their usage into clusters (one
per genotype), a source of variance that a single overdispersion per
unit does not describe. The module counts, within each condition, the
deep units whose sample proportions fall into two separated clusters:
the best split of the sorted proportions leaves at least
``MIN_CLUSTER`` samples (and a fifth of them) on each side, the means
of the two sides differ by at least ``MIN_SHIFT``, and the gap between
the sides is at least half of that difference and ``GAP_SE`` binomial
standard errors.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import math

import numpy as np

from diuqc.features import feature, group_scope
from diuqc.units import GroupFit, pooled_proportion

# Name of the module in the output.
MODULE = "genetic"
# Smallest gene total in every sample of a tested unit.
MIN_DEPTH = 20
# Smallest number of samples per cluster, and smallest share of them.
MIN_CLUSTER = 2
MIN_CLUSTER_SHARE = 0.2
# Smallest difference of mean proportion between the clusters.
MIN_SHIFT = 0.2
# Smallest gap between the clusters, as a share of their difference
# and in binomial standard errors.
GAP_SHARE = 0.5
GAP_SE = 4.0


def cluster_size(n_samples: int) -> int:
    """Smallest number of samples on each side of a split.

    Args:
        n_samples: Samples of the condition.

    Returns:
        The size; a condition with fewer than twice as many samples
        is not tested.
    """
    result = max(MIN_CLUSTER, math.ceil(MIN_CLUSTER_SHARE * n_samples))

    return result


def bimodal_units(fit: GroupFit) -> tuple[np.ndarray, np.ndarray]:
    """Units of one condition whose usage splits into two clusters.

    Args:
        fit: Variance fit of the condition.

    Returns:
        Mask of the tested units (deep enough) and, among all units,
        the mask of the bimodal ones.
    """
    units = fit.units
    n = units.y.shape[1]
    size = cluster_size(n)
    tested = units.t.min(axis=1) >= MIN_DEPTH
    props = np.sort(units.y / units.t, axis=1)
    p_bar = pooled_proportion(units)
    se = np.sqrt(p_bar * (1 - p_bar) / np.median(units.t, axis=1))
    cumulative = np.cumsum(props, axis=1)
    bimodal = np.zeros(len(units), dtype=bool)
    for split in range(size, n - size + 1):
        low = cumulative[:, split - 1] / split
        high = (cumulative[:, -1] - cumulative[:, split - 1]) / (n - split)
        shift = high - low
        gap = props[:, split] - props[:, split - 1]
        bimodal |= ((shift >= MIN_SHIFT) & (gap >= GAP_SHARE * shift)
                    & (gap >= GAP_SE * se))
    result = (tested, bimodal & tested)

    return result


def group_rows(fit: GroupFit, condition: str) -> list[dict]:
    """Genetic-effect metric of one condition.

    Args:
        fit: Variance fit of the condition.
        condition: Condition.

    Returns:
        Row ``bimodal_share``.
    """
    scope = group_scope(condition)
    n = fit.units.y.shape[1]
    size = cluster_size(n)
    if n < 2 * size:
        row = feature(MODULE, "bimodal_share", scope, None,
                      f"needs at least {2 * size} samples")
    else:
        tested, bimodal = bimodal_units(fit)
        value = bimodal.sum() / tested.sum() if tested.any() else None
        row = feature(MODULE, "bimodal_share", scope, value,
                      f"{int(bimodal.sum())} of {int(tested.sum())} "
                      f"units with depth >= {MIN_DEPTH} split the "
                      f"samples into two clusters")
    result = [row]

    return result
