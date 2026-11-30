"""
findings.py

Findings of the diuQC report: short sentences, in plain language, on
what is unusual in the dataset, why it matters for differential
isoform usage and what to do about it. A finding comes either from a
metric with a fixed cut from the literature that is amber or red, or
from a topic of the glossary whose metrics lie outside the central
range of the reference null partitions. The many summaries of one
topic (for example the quantiles of rho) give one finding, driven by
the most extreme of them. Findings describe; they are not validated
predictions of failure (the calibration of cuts was negative).

Version: 0.2
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import math
from dataclasses import dataclass

import pandas as pd

from diuqc.glossary import TOPICS, describe, scope_label

# Percentile below which (or above 100 minus which) a value is unusual
# among the reference partitions.
EXTREME_PERCENTILE = 5.0
# Most findings from the reference partitions shown in the report.
MAX_UNUSUAL = 6
# Topics with at least this many summaries need a share of them to be
# unusual (one extreme summary out of many is expected by chance).
MANY_SUMMARIES = 5
MIN_UNUSUAL_SHARE = 0.2
# Order of the levels of the findings.
LEVELS = ("red", "amber", "unusual")


@dataclass(frozen=True)
class Finding:
    """One finding of the report.

    Attributes:
        level: ``red`` or ``amber`` (fixed cut) or ``unusual``.
        title: Short title.
        evidence: What is seen in the dataset, with the numbers.
        meaning: Why it matters for a DIU analysis.
        action: What to do (may be empty).
        module: Module of the metrics behind the finding.
    """

    level: str
    title: str
    evidence: str
    meaning: str
    action: str
    module: str

    @property
    def text(self) -> str:
        """What is seen and why it matters, in one paragraph.

        Returns:
            The evidence followed by the meaning.
        """
        result = f"{self.evidence} {self.meaning}".strip()

        return result


def format_value(value: float) -> str:
    """Compact text of a value.

    Args:
        value: Number or NaN.

    Returns:
        Up to three significant digits, or a dash.
    """
    if pd.isna(value):
        text = "–"
    elif float(value).is_integer() and abs(value) < 1e6:
        text = f"{int(value)}"
    else:
        text = f"{value:.3g}"
    result = text

    return result


def format_percentile(value: float) -> str:
    """Text of a percentile.

    Args:
        value: Percentile in [0, 100].

    Returns:
        Rounded percentile; ``< 1`` and ``> 99`` at the ends.
    """
    if value < 1:
        text = "< 1"
    elif value > 99:
        text = "> 99"
    else:
        text = f"{value:.0f}"
    result = text

    return result


def main_rows(features: pd.DataFrame) -> pd.DataFrame:
    """Rows of the full samples (no recalculation without a sample).

    Args:
        features: Flagged metric rows.

    Returns:
        The rows whose scope has no ``without`` part.
    """
    result = features[~features["scope"].str.contains("/without:",
                                                      regex=False)]

    return result


def flagged_findings(features: pd.DataFrame) -> list[Finding]:
    """Findings of the metrics with fixed cuts that are amber or red.

    Args:
        features: Flagged metric rows.

    Returns:
        One finding per flagged row, red first.
    """
    rows = main_rows(features)
    rows = rows[rows["flag"].isin(["red", "amber"])]
    rows = rows.assign(rank=rows["flag"].map({"red": 0, "amber": 1}))
    found = []
    for _, row in rows.sort_values("rank", kind="stable").iterrows():
        entry = describe(row["metric"])
        topic = TOPICS[entry.topic]
        low = row["direction"] == "low"
        meaning = topic.low if low else topic.high
        action = topic.action_low if low else topic.action_high
        # The first clause of the reason holds the detail; the rest
        # repeats the meaning of the topic.
        detail = str(row["reason"]).split(";")[0]
        where = ("" if row["scope"] == "dataset"
                 else f"{scope_label(row['scope'])}; ")
        evidence = (f"{entry.name} = {format_value(row['value'])} "
                    f"({where}{detail}).")
        found.append(Finding(row["flag"], topic.title_for(not low),
                             evidence, meaning, action, row["module"]))
    result = found

    return result


def topic_finding(topic_key: str, rows: pd.DataFrame, reads: str,
                  n_partitions: int) -> tuple[float, Finding] | None:
    """Finding of one topic from its unusual rows.

    Args:
        topic_key: Key of the topic in ``TOPICS``.
        rows: Rows of the topic with a percentile.
        reads: ``short`` or ``long``.
        n_partitions: Reference partitions of the same technology.

    Returns:
        (extremeness, finding), or None when too few rows of a
        direction with a meaning are unusual. Extremeness is the
        distance of the most extreme percentile to its end (smaller =
        more extreme).
    """
    topic = TOPICS[topic_key]
    pct = rows["ref_percentile"]
    high = rows[(pct >= 100 - EXTREME_PERCENTILE)] if topic.high else (
        rows.iloc[0:0])
    low = rows[(pct <= EXTREME_PERCENTILE)] if topic.low else (
        rows.iloc[0:0])
    needed = (1 if len(rows) < MANY_SUMMARIES
              else max(2, math.ceil(MIN_UNUSUAL_SHARE * len(rows))))
    found = None
    if max(len(high), len(low)) >= needed:
        is_high = len(high) >= len(low)
        side = high if is_high else low
        other = low if is_high else high
        distance = (100 - side["ref_percentile"] if is_high
                    else side["ref_percentile"])
        top = side.loc[distance.idxmin()]
        entry = describe(top["metric"])
        word = "above the 95th" if is_high else "below the 5th"
        panel = (f"percentile of the {n_partitions} {reads}-read "
                 f"reference partitions")
        where = (f"{format_value(top['value'])}, percentile "
                 f"{format_percentile(top['ref_percentile'])}")
        if len(rows) > 1:
            detail = (f"{len(side)} of {len(rows)} summaries lie {word} "
                      f"{panel}; the most extreme is "
                      f"{entry.name.lower()} in "
                      f"{scope_label(top['scope'])} ({where}).")
        else:
            detail = (f"{entry.name} = {format_value(top['value'])} "
                      f"({scope_label(top['scope'])}) lies {word} "
                      f"{panel} (percentile "
                      f"{format_percentile(top['ref_percentile'])}).")
        if len(other) > 0:
            detail += (f" {len(other)} other summaries lie at the "
                       f"opposite end.")
        meaning = topic.high if is_high else topic.low
        action = topic.action_high if is_high else topic.action_low
        found = (float(distance.min()),
                 Finding("unusual", topic.title_for(is_high), detail,
                         meaning, action, top["module"]))
    result = found

    return result


def unusual_findings(features: pd.DataFrame, reads: str,
                     n_partitions: int) -> list[Finding]:
    """Findings of the topics that lie outside the reference range.

    Args:
        features: Flagged metric rows.
        reads: ``short`` or ``long``.
        n_partitions: Reference partitions of the same technology.

    Returns:
        Up to ``MAX_UNUSUAL`` findings, most extreme first.
    """
    rows = main_rows(features)
    rows = rows[rows["flag"].eq("info") & rows["ref_percentile"].notna()]
    topics = rows["metric"].map(lambda m: describe(m).topic)
    scored = []
    for key in dict.fromkeys(topics):
        if key != "other":
            found = topic_finding(key, rows[topics == key], reads,
                                  n_partitions)
            if found is not None:
                scored.append(found)
    scored.sort(key=lambda pair: pair[0])
    result = [finding for _, finding in scored[:MAX_UNUSUAL]]

    return result


def all_findings(features: pd.DataFrame, reads: str,
                 n_partitions: int) -> list[Finding]:
    """Findings of the report, flagged ones first.

    Args:
        features: Flagged metric rows.
        reads: ``short`` or ``long``.
        n_partitions: Reference partitions of the same technology
            (0 when there are none, which skips the unusual findings).

    Returns:
        The findings.
    """
    found = flagged_findings(features)
    if n_partitions > 0 and not math.isnan(n_partitions):
        found += unusual_findings(features, reads, n_partitions)
    result = found

    return result
