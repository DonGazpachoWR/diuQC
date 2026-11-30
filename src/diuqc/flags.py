"""
flags.py

Traffic-light flags of the metrics. ``thresholds.tsv`` gives, per
metric and technology (``reads`` = ``short``, ``long`` or ``all``), the
direction of the metric (``high`` when large values are worse, ``low``
when small ones are) and two cuts. For a ``high`` metric the flag is
green up to the green cut, amber up to the amber cut and red above;
for a ``low`` metric the cuts are minimums. In v0.1 only the metrics
with cuts from the literature are coloured: the calibration on null
partitions of the benchmark found no metric that predicts when limma
or edgeR make calls (README). The other metrics are ``info`` and carry
their percentile among the reference null partitions of the same
technology and scope (``reference_features.tsv.gz``); the signature
metrics of the quantifier are always ``info`` and metrics that could
not be computed are ``grey``.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import math
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd

# Columns of thresholds.tsv.
THRESHOLD_COLUMNS = ("metric", "reads", "direction", "green", "amber",
                     "n_ref", "source")
# Metrics reported without a flag (signature of the quantifier).
INFO_ONLY = ("fractional_share", "ism_share", "mono_share")
# Order of the flags from worst to best, for summaries.
FLAG_ORDER = ("red", "amber", "green", "info", "grey")
# Columns of reference_features.tsv.gz.
REFERENCE_COLUMNS = ("dataset", "family", "reads", "kind",
                     "fdp_controlled", "metric", "scope", "value")
# Fewest reference values that give a percentile.
MIN_REFERENCES = 20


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


def load_references(path: Path | None = None,
                    exclude_family: str | None = None) -> pd.DataFrame:
    """Values of the metrics in the reference null partitions.

    Args:
        path: reference_features.tsv(.gz) to use; the one of the
            package when None.
        exclude_family: Family of datasets left out of the references,
            for a dataset that is itself in them (validation only).

    Returns:
        The table, with ``scope`` reduced to its kind (``group``,
        ``contrast`` or ``dataset``).

    Raises:
        ValueError: If columns are missing or the family to exclude is
            not in the references.
    """
    source = (path if path is not None else resources.files("diuqc")
              / "data" / "reference_features.tsv.gz")
    table = pd.read_csv(source, sep="\t", compression="infer")
    missing = set(REFERENCE_COLUMNS) - set(table.columns)
    if missing:
        raise ValueError(f"reference_features misses {sorted(missing)}")
    if exclude_family is not None:
        if exclude_family not in set(table["family"]):
            raise ValueError(f"family {exclude_family!r} is not in the "
                             f"references; families: "
                             f"{sorted(set(table['family']))}")
        table = table[table["family"] != exclude_family]
    result = table.assign(scope=table["scope"].map(scope_kind))

    return result


def scope_kind(scope: str) -> str:
    """Kind of a scope: ``group:A/without:S`` -> ``group``.

    Args:
        scope: Scope of a metric row.

    Returns:
        The part before the first colon or slash.
    """
    result = scope.split("/")[0].split(":")[0]

    return result


def percentile(value: float, references: np.ndarray) -> float:
    """Mid-rank percentile of a value among reference values.

    Args:
        value: Metric value.
        references: Reference values.

    Returns:
        Percentage of references below the value, ties counting one
        half.
    """
    below = np.sum(references < value) + 0.5 * np.sum(references == value)
    result = float(100.0 * below / len(references))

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


def add_flags(rows: list[dict], thresholds: pd.DataFrame, reads: str,
              references: pd.DataFrame | None = None) -> pd.DataFrame:
    """Flag every metric row.

    Args:
        rows: Metric rows of the modules.
        thresholds: Output of ``load_thresholds``.
        reads: ``short`` or ``long``.
        references: Output of ``load_references``; without it the
            metrics without cuts get no percentile.

    Returns:
        The rows as a table with ``direction``, ``green_cut``,
        ``amber_cut``, ``flag`` and ``ref_percentile`` added.
    """
    pools = {}
    if references is not None:
        same = references[references["reads"] == reads]
        pools = {key: block["value"].dropna().to_numpy(float)
                 for key, block in same.groupby(["metric", "scope"])}
    out = []
    for row in rows:
        row = dict(row)
        cut = find_cut(thresholds, row["metric"], reads)
        row.update(direction="", green_cut=math.nan, amber_cut=math.nan,
                   ref_percentile=math.nan)
        if math.isnan(row["value"]):
            row["flag"] = "grey"
        elif row["metric"] in INFO_ONLY:
            row["flag"] = "info"
        elif cut is None:
            row["flag"] = "info"
            pool = pools.get((row["metric"], scope_kind(row["scope"])),
                             np.empty(0))
            if len(pool) >= MIN_REFERENCES:
                row["ref_percentile"] = percentile(row["value"], pool)
        else:
            row.update(direction=cut["direction"], green_cut=cut["green"],
                       amber_cut=cut["amber"],
                       flag=flag_value(row["value"], cut))
            if str(cut["source"]).startswith("shared"):
                row["reason"] += f" [{cut['source']}]"
        out.append(row)
    columns = ["module", "metric", "scope", "value", "direction",
               "green_cut", "amber_cut", "flag", "reason",
               "ref_percentile"]
    result = pd.DataFrame(out, columns=columns)

    return result
