"""
test_cuts.py

Tests of the calibration of the cuts on labelled null splits.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
import pandas as pd

from diuqc import cuts


def toy(n_families: int = 4, per_family: int = 40,
        reads: str = "long", seed: int = 0) -> tuple[pd.DataFrame,
                                                     pd.DataFrame]:
    """Features and labels where one metric predicts failure.

    ``signal`` is larger in failing sets, ``depth`` smaller, and
    ``noise`` unrelated; family f0 is held out.
    """
    rng = np.random.default_rng(seed)
    set_rows, feature_rows = [], []
    for f in range(n_families):
        for i in range(per_family):
            set_id = f"{reads}{f}_{i}"
            failed = bool(rng.random() < 0.3 + 0.1 * f)
            set_rows.append({"set_id": set_id, "family": f"{reads}{f}",
                             "reads": reads, "kind": "real",
                             "failed": failed, "holdout": f == 0})
            values = {"signal": rng.normal(2.0 if failed else 0.0, 0.5),
                      "depth": rng.normal(10.0 if failed else 30.0, 4),
                      "noise": rng.normal()}
            for metric, value in values.items():
                for scope in ("group:A", "group:B"):
                    feature_rows.append({
                        "set_id": set_id, "module": "m", "metric": metric,
                        "scope": scope,
                        "value": value + rng.normal(0, 0.05)})
    result = (pd.DataFrame(feature_rows), pd.DataFrame(set_rows))

    return result


def test_weighted_auc() -> None:
    score = np.array([0.1, 0.2, 0.8, 0.9])
    label = np.array([False, False, True, True])
    weight = np.ones(4)
    assert cuts.weighted_auc(score, label, weight) == 1.0
    assert cuts.weighted_auc(score, ~label, weight) == 0.0
    assert cuts.weighted_auc(np.ones(4), label, weight) == 0.5


def test_isotonic_fit_is_monotone() -> None:
    x = np.array([1, 2, 3, 4, 5, 6], float)
    y = np.array([0, 1, 0, 1, 1, 1], float)
    xs, rates = cuts.isotonic_fit(x, y, np.ones(6))
    assert (np.diff(rates) >= 0).all()
    assert cuts.predict(xs, rates, np.array([0.0, 10.0])).tolist() == [
        rates[0], rates[-1]]


def test_predictive_metrics_get_cuts_and_noise_does_not() -> None:
    features, sets = toy()
    table = cuts.calibrate(features, sets)
    found = table.set_index("metric")
    assert {"signal", "depth"} <= set(found.index)
    assert "noise" not in found.index
    assert found.loc["signal", "direction"] == "high"
    assert found.loc["depth", "direction"] == "low"
    assert found.loc["signal", "green"] <= found.loc["signal", "amber"]
    assert found.loc["depth", "green"] >= found.loc["depth", "amber"]
    # Only three fitting families of one technology: enough to fit.
    assert (table["reads"] == "long").all()


def test_few_families_use_shared_cuts() -> None:
    long_f, long_s = toy(n_families=4, reads="long")
    short_f, short_s = toy(n_families=3, reads="short", seed=1)
    features = pd.concat([long_f, short_f])
    sets = pd.concat([long_s, short_s])
    table = cuts.calibrate(features, sets)
    signal = table[table["metric"] == "signal"]
    assert set(signal["reads"]) == {"long", "all"}
    shared = signal[signal["reads"] == "all"].iloc[0]
    assert shared["source"].startswith("shared")


def test_holdout_is_not_fitted_but_scored() -> None:
    features, sets = toy()
    evaluation = cuts.evaluate(features, sets)
    held = evaluation[evaluation["holdout"]]
    assert (held["scored_by"] == "final").all()
    assert (evaluation.loc[~evaluation["holdout"], "scored_by"]
            == "lofo").all()
    summary = cuts.summarize(evaluation)
    red = summary[(summary["rule"] == "red_or_amber")
                  & (summary["scored_by"] == "lofo")].iloc[0]
    assert red["sensitivity"] > 0.8
    assert red["specificity"] > 0.6
