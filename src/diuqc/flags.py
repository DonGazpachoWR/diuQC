"""
flags.py

Traffic-light flags of the metrics. ``thresholds.tsv`` gives, per
metric and technology (``reads`` = ``short``, ``long`` or ``all``), the
direction of the metric (``high`` when large values are worse, ``low``
when small ones are) and two cuts. For a ``high`` metric the flag is
green up to the green cut, amber up to the amber cut and red above;
for a ``low`` metric the cuts are minimums. The calibrated cuts are
the largest value among the simulated datasets where the DIU methods
kept the FDR (green) and among the real ones (amber); a technology with
fewer than three references uses the cuts of both (``reads`` = ``all``,
source starting with "shared"). Metrics without cuts are ``info``, as
the signature metrics of the quantifier always are, and metrics that
could not be computed are ``grey``.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import math
from importlib import resources
from pathlib import Path

import pandas as pd

# Columns of thresholds.tsv.
THRESHOLD_COLUMNS = ("metric", "reads", "direction", "green", "amber",
                     "n_ref", "source")
# Metrics reported without a flag (signature of the quantifier).
INFO_ONLY = ("fractional_share", "ism_share", "mono_share")
# Order of the flags from worst to best, for summaries.
FLAG_ORDER = ("red", "amber", "green", "info", "grey")


def load_thresholds(path: Path | None = None) -> pd.DataFrame:
    """Read the cuts of the flags.

    Args:
        path: thresholds.tsv to use; the one of the package when None.

    Returns:
        The table.

    Raises:
        ValueError: If columns are missing or a direction is unknown.
    """
    source = (path if path is not None
              else resources.files("diuqc") / "data" / "thresholds.tsv")
    table = pd.read_csv(source, sep="\t", dtype={"metric": str,
                                                 "reads": str})
    missing = set(THRESHOLD_COLUMNS) - set(table.columns)
    if missing:
        raise ValueError(f"thresholds.tsv misses {sorted(missing)}")
    if not table["direction"].isin(["high", "low"]).all():
        raise ValueError("direction must be high or low")
    result = table

    return result


def find_cut(thresholds: pd.DataFrame, metric: str, reads: str
             ) -> pd.Series | None:
    """Cut row of a metric for one technology.

    The exact metric name is looked up before its base (the part
    before a colon), and the technology before ``all``.

    Args:
        thresholds: Output of ``load_thresholds``.
        metric: Metric name.
        reads: ``short`` or ``long``.

    Returns:
        The row, or None when the metric has no cut.
    """
    found = None
    for name in (metric, metric.split(":")[0]):
        for tech in (reads, "all"):
            match = thresholds[(thresholds["metric"] == name)
                               & (thresholds["reads"] == tech)]
            if found is None and len(match):
                found = match.iloc[0]
    result = found

    return result


def flag_value(value: float, cut: pd.Series) -> str:
    """Flag of a value given its cut row.

    Args:
        value: Metric value (finite).
        cut: Row of thresholds.tsv.

    Returns:
        ``green``, ``amber`` or ``red``.
    """
    sign = 1.0 if cut["direction"] == "high" else -1.0
    if sign * value <= sign * cut["green"]:
        flag = "green"
    elif sign * value <= sign * cut["amber"]:
        flag = "amber"
    else:
        flag = "red"
    result = flag

    return result


def add_flags(rows: list[dict], thresholds: pd.DataFrame, reads: str
              ) -> pd.DataFrame:
    """Flag every metric row.

    Args:
        rows: Metric rows of the modules.
        thresholds: Output of ``load_thresholds``.
        reads: ``short`` or ``long``.

    Returns:
        The rows as a table with ``direction``, ``green_cut``,
        ``amber_cut`` and ``flag`` added.
    """
    out = []
    for row in rows:
        row = dict(row)
        cut = find_cut(thresholds, row["metric"], reads)
        row.update(direction="", green_cut=math.nan, amber_cut=math.nan)
        if math.isnan(row["value"]):
            row["flag"] = "grey"
        elif row["metric"] in INFO_ONLY:
            row["flag"] = "info"
        elif cut is None:
            row["flag"] = "info"
            row["reason"] += " (no reference cut yet)"
        else:
            row.update(direction=cut["direction"], green_cut=cut["green"],
                       amber_cut=cut["amber"],
                       flag=flag_value(row["value"], cut))
            if str(cut["source"]).startswith("shared"):
                row["reason"] += f" [{cut['source']}]"
        out.append(row)
    columns = ["module", "metric", "scope", "value", "direction",
               "green_cut", "amber_cut", "flag", "reason"]
    result = pd.DataFrame(out, columns=columns)

    return result
