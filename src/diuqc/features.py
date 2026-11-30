"""
features.py

Row format of the metrics of diuqc. Every module returns a list of
rows with the module, the metric, its scope (``dataset``,
``group:<condition>``, ``contrast``, ``sample:<name>`` or
``group:<condition>/without:<samples>``), the value and a reason that
explains it; the flags are added afterwards (``flags.py``).

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import math

# Columns of a metric row before the flags.
ROW_COLUMNS = ("module", "metric", "scope", "value", "reason")


def feature(module: str, metric: str, scope: str, value: float | None,
            reason: str = "") -> dict:
    """One metric row.

    Args:
        module: Module that measures it.
        metric: Metric name; a parameter follows a colon
            (``cramer_v:batch``).
        scope: Samples the value refers to.
        value: Value, or None (NaN) when it cannot be computed, in
            which case ``reason`` says why.
        reason: Explanation of the value.

    Returns:
        The row as a dict with the keys of ``ROW_COLUMNS``.
    """
    number = math.nan if value is None else float(value)
    result = {"module": module, "metric": metric, "scope": scope,
              "value": number, "reason": reason}

    return result


def group_scope(condition: str, without: list[str] | None = None) -> str:
    """Scope label of a group, optionally without some samples.

    Args:
        condition: Condition of the group.
        without: Samples left out.

    Returns:
        ``group:<condition>`` or ``group:<condition>/without:<s1,s2>``.
    """
    result = f"group:{condition}"
    if without:
        result += "/without:" + ",".join(without)

    return result
