"""
test_units.py

Tests of the binary units, the rho estimates and the usage z test.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
from scipy import special
from synthetic import simulate

from diuqc.units import (
    Units,
    build_units,
    fit_group,
    one_unit_per_gene,
    usage_z,
)


def units_of(**kwargs: object) -> Units:
    """Units of the samples of condition A of a simulated dataset."""
    data = simulate(**kwargs)
    samples = [s for s in data["counts"].columns if s.startswith("A")]
    gene_of = data["meta"].set_index("transcript")["gene"]
    result = build_units(data["counts"][samples], gene_of)

    return result


def test_units_keep_genes_with_two_isoforms() -> None:
    units = units_of(n_genes=200)
    counts = np.unique(units.genes, return_counts=True)[1]
    assert counts.min() >= 2
    assert (units.t > 0).all()
    assert np.allclose(units.t, units.t.round())


def test_binomial_data_have_rho_near_zero() -> None:
    fit = fit_group(units_of(n_genes=800, n_per_group=8))
    assert abs(np.median(fit.rho)) < 0.01
    assert fit.trend.max() < 0.01
    assert 0.85 < (fit.resid ** 2).mean() < 1.15


def test_overdispersed_data_have_rho_near_truth() -> None:
    fit = fit_group(units_of(n_genes=800, n_per_group=8, rho=0.05))
    assert 0.02 < np.median(fit.rho) < 0.08
    assert 0.8 < (fit.resid ** 2).mean() < 1.3


def test_one_unit_per_gene() -> None:
    genes = np.array(["a", "a", "b", "b", "b", "c"])
    mask = one_unit_per_gene(genes, seed=0)
    assert mask.sum() == 3
    assert set(genes[mask]) == {"a", "b", "c"}


def test_usage_z_is_calibrated_on_null_halves() -> None:
    units = units_of(n_genes=1500, n_per_group=8, rho=0.03)
    fit = fit_group(units)
    keep = one_unit_per_gene(units.genes, seed=0)
    first = np.arange(8) < 4
    z = usage_z(units.take(keep), first, fit.trend[keep])
    share = np.mean(2 * special.ndtr(-np.abs(z)) < 0.05)
    assert 0.02 < share < 0.09
