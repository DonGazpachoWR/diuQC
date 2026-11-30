"""
density.py

Signal-density module of diuQC, the only one that uses the contrast.
Every unit is tested between the two conditions with the beta-binomial
z test of the rho trend (estimated within each condition, so the
difference between conditions does not widen it), and the empirical
null of Efron (2004) is fitted per depth stratum: a normal N(mu*,
sigma*^2) by maximum likelihood on the z-scores of a central window,
with the window of satuRn (two passes, half width b sc with
b = 4.3 exp(-0.26 log10 N)). A stratum with sigma* above
``DENSE_SIGMA`` and a Storey null fraction below ``DENSE_PI0`` raises
the dense-signal warning of the frozen DIU method: with so many changes
the central window is no longer null and an empirical null hides them.
The z-scores are returned for the figure of the report.

Version: 0.2
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from diuqc.features import feature
from diuqc.units import (
    Units,
    one_unit_per_gene,
    rho_moments,
    rho_trend,
    usage_z,
)

# Name of the module in the output.
MODULE = "density"
# Rule of the dense-signal warning of the frozen method.
DENSE_SIGMA = 1.5
DENSE_PI0 = 0.7
# Largest number of depth strata and smallest units per stratum.
N_STRATA = 10
MIN_STRATUM = 2000
# Window factor of the central fit, as satuRn.
WINDOW_A = 4.3
WINDOW_B = -0.26
# Largest |z| in the fit.
MAX_ABS_Z = 10.0
# Lambda of the Storey null fraction.
STOREY_LAMBDA = 0.5
# Seed of the choice of one unit per gene.
UNIT_SEED = 13


def window_fit(z_values: np.ndarray, centre: float, half_width: float,
               start: tuple[float, float]) -> tuple[float, float]:
    """Normal truncated to a window, fitted by maximum likelihood.

    Args:
        z_values: Finite z-scores.
        centre: Centre of the window.
        half_width: Half width of the window.
        start: Starting mean and standard deviation.

    Returns:
        Mean and standard deviation.

    Raises:
        ValueError: If fewer than 10 z-scores fall in the window.
    """
    lower, upper = centre - half_width, centre + half_width
    inside = z_values[(z_values >= lower) & (z_values <= upper)]
    if len(inside) < 10:
        raise ValueError("Too few z-scores in the central window")

    def neg_loglik(params: np.ndarray) -> float:
        """Negative log-likelihood of the truncated normal.

        Args:
            params: Mean and log standard deviation.

        Returns:
            The negative log-likelihood of the z-scores in the window.
        """
        mean, log_sd = params
        sd = np.exp(log_sd)
        mass = (special.ndtr((upper - mean) / sd)
                - special.ndtr((lower - mean) / sd))
        value = (len(inside) * (log_sd + np.log(max(mass, 1e-300)))
                 + 0.5 * np.sum(((inside - mean) / sd) ** 2))

        return value

    fit = optimize.minimize(neg_loglik, np.array([start[0],
                                                  np.log(start[1])]),
                            method="Nelder-Mead",
                            options={"xatol": 1e-8, "fatol": 1e-10,
                                     "maxiter": 5000})
    result = (float(fit.x[0]), float(np.exp(fit.x[1])))

    return result


def empirical_null(z_values: np.ndarray) -> tuple[float, float]:
    """mu* and sigma* of the empirical null of a set of z-scores.

    Args:
        z_values: z-scores.

    Returns:
        mu* and sigma*.
    """
    mid = z_values[np.isfinite(z_values) & (np.abs(z_values) < MAX_ABS_Z)]
    width = WINDOW_A * np.exp(WINDOW_B * np.log10(len(mid)))
    median = float(np.median(mid))
    q25, q75 = np.quantile(mid, [0.25, 0.75])
    scale = (q75 - q25) / (2 * stats.norm.ppf(0.75))
    first = window_fit(mid, median, width * scale, (median, scale))
    result = window_fit(mid, first[0], width * first[1], first)

    return result


def contrast_trend(units: Units, conditions: np.ndarray) -> np.ndarray:
    """Rho trend estimated within each condition and averaged.

    Args:
        units: Binary units of the samples of both conditions.
        conditions: Condition of every sample.

    Returns:
        Trended rho of every unit.
    """
    rhos = [rho_moments(units.subset([s for s, c in zip(
        units.samples, conditions, strict=True) if c == level]))
        for level in np.unique(conditions)]
    result = rho_trend(units.t.mean(axis=1), np.mean(rhos, axis=0))

    return result


def null_table(z_values: np.ndarray, depth: np.ndarray) -> pd.DataFrame:
    """Empirical null and Storey null fraction per depth stratum.

    Args:
        z_values: z-scores of the units.
        depth: Mean gene total of the units.

    Returns:
        One row per stratum with ``units``, ``depth_min``,
        ``depth_max``, ``mu``, ``sigma`` and ``pi0``.
    """
    n_strata = int(max(1, min(N_STRATA, len(z_values) // MIN_STRATUM)))
    labels = pd.qcut(np.log(depth), n_strata, labels=False,
                     duplicates="drop")
    p_values = 2 * special.ndtr(-np.abs(z_values))
    rows = []
    for label in np.unique(labels):
        member = labels == label
        mean, sd = empirical_null(z_values[member])
        pi0 = min(1.0, float(np.mean(p_values[member] > STOREY_LAMBDA))
                  / (1 - STOREY_LAMBDA))
        rows.append({"stratum": int(label), "units": int(member.sum()),
                     "depth_min": float(depth[member].min()),
                     "depth_max": float(depth[member].max()),
                     "mu": mean, "sigma": sd, "pi0": pi0})
    result = pd.DataFrame(rows)

    return result


def run(units: Units, conditions: np.ndarray, first: str
        ) -> tuple[list[dict], pd.DataFrame, np.ndarray]:
    """All the metrics of the signal-density module.

    Args:
        units: Binary units of the samples of the two conditions.
        conditions: Condition of every sample of the units.
        first: Condition taken as the first of the contrast.

    Returns:
        Rows ``sigma_max``, ``pi0_min`` and ``dense_signal``, the
        table of strata and the z-scores of the units.
    """
    keep = one_unit_per_gene(units.genes, UNIT_SEED)
    kept = units.take(keep)
    trend = contrast_trend(kept, conditions)
    z_values = usage_z(kept, conditions == first, trend)
    table = null_table(z_values, kept.t.mean(axis=1))
    dense = bool(((table["sigma"] > DENSE_SIGMA)
                  & (table["pi0"] < DENSE_PI0)).any())
    detail = f"{len(table)} depth strata of {len(z_values)} genes"
    rows = [feature(MODULE, "sigma_max", "contrast",
                    table["sigma"].max(),
                    f"largest sigma* of the empirical null; {detail}"),
            feature(MODULE, "pi0_min", "contrast", table["pi0"].min(),
                    f"smallest Storey null fraction; {detail}"),
            feature(MODULE, "dense_signal", "contrast", int(dense),
                    f"1 when a stratum has sigma* > {DENSE_SIGMA} and "
                    f"pi0 < {DENSE_PI0}: an empirical null would hide "
                    f"real changes")]
    result = (rows, table, z_values)

    return result
