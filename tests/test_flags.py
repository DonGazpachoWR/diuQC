"""
test_flags.py

Tests of the traffic-light flags.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import pandas as pd
import pytest

from diuqc.features import feature
from diuqc.flags import add_flags, load_references, load_thresholds

CUTS = pd.DataFrame([
    {"metric": "rho_q90_d0", "reads": "long", "direction": "high",
     "green": 0.1, "amber": 0.3, "n_ref": 4, "source": "calibrated"},
    {"metric": "rho_q90_d0", "reads": "all", "direction": "high",
     "green": 0.2, "amber": 0.5, "n_ref": 6,
     "source": "shared: 2 references for short"},
    {"metric": "replicates_min", "reads": "all", "direction": "low",
     "green": 7, "amber": 3, "n_ref": 0, "source": "literature"},
    {"metric": "cramer_v", "reads": "all", "direction": "high",
     "green": 0.3, "amber": 0.7, "n_ref": 0, "source": "proposed"}])


def flag_of(metric: str, value: float | None, reads: str = "long"
            ) -> pd.Series:
    """Flagged row of one metric value."""
    rows = [feature("m", metric, "dataset", value, "why")]
    result = add_flags(rows, CUTS, reads).iloc[0]

    return result


@pytest.mark.parametrize(("value", "flag"), [(0.05, "green"),
                                             (0.1, "green"),
                                             (0.2, "amber"),
                                             (0.31, "red")])
def test_high_direction(value: float, flag: str) -> None:
    assert flag_of("rho_q90_d0", value)["flag"] == flag


@pytest.mark.parametrize(("value", "flag"), [(8, "green"), (7, "green"),
                                             (4, "amber"), (3, "amber"),
                                             (2, "red")])
def test_low_direction(value: float, flag: str) -> None:
    assert flag_of("replicates_min", value)["flag"] == flag


def test_shared_cut_is_used_and_named() -> None:
    row = flag_of("rho_q90_d0", 0.25, reads="short")
    assert row["flag"] == "amber"
    assert "shared" in row["reason"]


def test_parameterised_metric_uses_base_cut() -> None:
    assert flag_of("cramer_v:batch", 0.9)["flag"] == "red"


def test_missing_value_is_grey_and_uncut_is_info() -> None:
    assert flag_of("rho_q90_d0", None)["flag"] == "grey"
    row = flag_of("pc1_excess", 3.0)
    assert row["flag"] == "info"
    assert row["reason"] == "why"


def test_signature_metrics_are_always_info() -> None:
    cuts = pd.concat([CUTS, pd.DataFrame([{
        "metric": "fractional_share", "reads": "all",
        "direction": "high", "green": 0, "amber": 0, "n_ref": 0,
        "source": "x"}])])
    rows = [feature("m", "fractional_share", "dataset", 0.9)]
    assert add_flags(rows, cuts, "long").iloc[0]["flag"] == "info"


def test_packaged_thresholds_load() -> None:
    table = load_thresholds()
    assert {"replicates_min", "dense_signal"} <= set(table["metric"])


def test_uncut_metric_gets_reference_percentile() -> None:
    refs = pd.DataFrame({"metric": "pc1_excess", "reads": "long",
                         "scope": "group", "value": range(1, 41)})
    rows = [feature("m", "pc1_excess", "group:A", 10.5, "why"),
            feature("m", "pc1_excess", "group:A", 10.5, "why")]
    table = add_flags(rows, CUTS, "long", refs)
    assert table.iloc[0]["flag"] == "info"
    assert table.iloc[0]["ref_percentile"] == pytest.approx(25.0)
    assert table.iloc[0]["reason"] == "why"
    short = add_flags(rows, CUTS, "short", refs).iloc[0]
    assert pd.isna(short["ref_percentile"])


def test_packaged_references_load() -> None:
    table = load_references()
    assert {"long", "short"} <= set(table["reads"])
    assert set(table["scope"]) <= {"group", "contrast", "dataset"}


def test_exclude_family_drops_it() -> None:
    every = load_references()
    family = every["family"].iloc[0]
    kept = load_references(exclude_family=family)
    assert family not in set(kept["family"])
    assert len(kept) == (every["family"] != family).sum()
    with pytest.raises(ValueError, match="not in the references"):
        load_references(exclude_family="no_such_family")
