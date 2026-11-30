"""
test_findings.py

Tests of the findings of the report: flagged checks give a finding,
a group of metrics gives one only when a fair share of it is extreme.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import pandas as pd

from diuqc.findings import all_findings
from diuqc.glossary import describe, scope_label


def rows(metric_percentiles: dict[str, float], flag: str = "info",
         direction: str = "") -> pd.DataFrame:
    """Flagged metric rows of condition A.

    Args:
        metric_percentiles: Metric -> reference percentile.
        flag: Flag of every row.
        direction: Direction of the cut, if any.

    Returns:
        Rows in the format of ``qc_features.tsv``.
    """
    result = pd.DataFrame([
        {"module": "variance", "metric": m, "scope": "group:A",
         "value": 0.01, "direction": direction, "green_cut": float("nan"),
         "amber_cut": float("nan"), "flag": flag, "reason": "why",
         "ref_percentile": p} for m, p in metric_percentiles.items()])

    return result


def test_flagged_check_gives_a_finding() -> None:
    table = rows({"replicates_min": float("nan")}, flag="amber",
                 direction="low")
    found = all_findings(table, "long", 550)
    assert [f.level for f in found] == ["amber"]
    assert "Add replicates" in found[0].action


def test_group_needs_a_share_of_extreme_metrics() -> None:
    names = [f"rho_q{q}_d{d}" for q in (50, 90, 99) for d in (0, 1, 2)]
    one = dict.fromkeys(names, 50.0) | {names[0]: 1.0}
    assert all_findings(rows(one), "long", 550) == []
    many = dict.fromkeys(names, 50.0) | dict.fromkeys(names[:3], 2.0)
    found = all_findings(rows(many), "long", 550)
    assert len(found) == 1
    assert found[0].title == "Replicates agree more than usual"
    assert "agree more" in found[0].text
    assert "3 of 9" in found[0].text


def test_glossary_names_parametric_metrics() -> None:
    assert describe("rho_q90_d2").name == "rho, 90th percentile, deep units"
    assert describe("cramer_v:lot").topic == "covariates"
    assert describe("unknown_metric").topic == "other"
    assert scope_label("group:A/without:S1") == "A without S1"
