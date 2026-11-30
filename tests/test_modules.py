"""
test_modules.py

Every artefact of the simulator must move its metric, and a clean
dataset must not.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
from conftest import qc_of, to_dataset, value_of
from synthetic import simulate

from diuqc import design
from diuqc.pipeline import run_qc


def test_outlier_sample_is_flagged(clean, messy) -> None:
    assert value_of(clean, "n_outlier_samples", "dataset") == 0
    assert value_of(messy, "n_outlier_samples", "dataset") == 1
    assert bool(messy.samples.loc["A0", "outlier"])
    scopes = set(messy.features["scope"])
    assert "group:A/without:A0" in scopes
    assert not any("without" in s for s in clean.features["scope"])


def test_refit_without_outlier_lowers_rho(messy) -> None:
    before = value_of(messy, "rho_q90_d1", "group:A")
    after = value_of(messy, "rho_q90_d1", "group:A/without:A0")
    assert after < before


def test_ties_are_detected(clean, messy) -> None:
    assert value_of(clean, "tie_genes", "dataset") < 0.02
    assert value_of(messy, "tie_genes", "dataset") > 0.2


def test_hidden_batch_raises_structure(clean, messy) -> None:
    assert value_of(clean, "pc1_excess", "group:B") < 1.2
    assert value_of(messy, "pc1_excess", "group:B") > 1.3
    assert value_of(messy, "cov_excess_r2:lot", "group:B") > 0.05


def test_bimodal_usage_is_detected(clean, messy) -> None:
    assert value_of(clean, "bimodal_share", "group:A") < 0.02
    assert value_of(messy, "bimodal_share", "group:A") > 0.1


def test_null_splits(clean, messy) -> None:
    assert 0.6 < value_of(clean, "null_excess", "group:A") < 1.5
    assert value_of(messy, "null_excess", "group:A") > 1.5


def test_too_few_replicates_are_grey() -> None:
    result = qc_of(n_per_group=3, n_genes=300)
    rows = result.features
    null = rows[rows["metric"] == "null_excess"]
    assert (null["flag"] == "grey").all()
    assert value_of(result, "replicates_min", "dataset") == 3


def test_dense_signal_only_moves_the_density_module() -> None:
    result = qc_of(n_per_group=4, n_genes=3000, dense=0.8, seed=2)
    assert value_of(result, "dense_signal", "contrast") == 1
    assert value_of(result, "sigma_max", "contrast") > 1.5
    assert 0.6 < value_of(result, "null_excess", "group:A") < 1.5


def test_confounded_covariate_has_high_association() -> None:
    data = simulate(n_genes=100)
    frame = data["design"].set_index("sample")
    frame["site"] = frame["condition"]
    row = design.covariate_association(frame, "site")
    assert row["value"] > 0.99
    assert "Nygaard" in row["reason"]


def test_covariate_with_one_level_per_sample_is_not_evaluable() -> None:
    data = simulate(n_genes=100)
    frame = data["design"].set_index("sample")
    frame["donor"] = [f"d{i}" for i in range(len(frame))]
    row = design.covariate_association(frame, "donor")
    assert np.isnan(row["value"])
    assert "one level per sample" in row["reason"]


def test_more_than_two_conditions_without_contrast() -> None:
    data = simulate(n_per_group=4, n_genes=200)
    data["design"].loc[[0, 1], "condition"] = "C"
    result = run_qc(to_dataset(data), "short")
    assert result.contrast is None
    rows = result.features
    dense = rows[rows["metric"] == "dense_signal"].iloc[0]
    assert dense["flag"] == "grey"
    assert np.isnan(dense["value"])


def test_tie_excess_is_amber_only_with_many_ties(clean, messy) -> None:
    clean_row = clean.features.query("metric == 'tie_excess'").iloc[0]
    messy_row = messy.features.query("metric == 'tie_excess'").iloc[0]
    assert clean_row["flag"] == "green"
    assert messy_row["flag"] == "amber"
