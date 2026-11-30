"""
quantifier.py

Quantifier-artefact module of diuQC. Version 0.1 only detects the
signature of the quantifier, not its effect on the DIU test. Ties: two
isoforms of a gene with the same count (>= ``TIE_MIN``) in at least
``TIE_FRACTION`` of the samples, as Bambu produces when it splits the
reads of indistinguishable isoforms equally; their rate is compared
with the rate between isoforms of different genes (``tie_excess``,
amber from ``TIE_FOLD`` times that rate when at least
``TIE_SHARE_FLOOR`` of the genes are tied). Fractional counts
(EM quantifiers) and the share of incomplete-splice-match and
mono-exonic isoforms among the units (SQANTI3 classification) are
reported for information. The tied pairs are kept for the figure of
the report.

Version: 0.3
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import math

import numpy as np
import pandas as pd

from diuqc.features import feature
from diuqc.io import Dataset
from diuqc.units import Units

# Name of the module in the output.
MODULE = "quantifier"
# Smallest count of both isoforms of a tied pair.
TIE_MIN = 2
# Share of the samples that must be tied for a pair to count.
TIE_FRACTION = 0.3
# Largest number of isoforms of a gene checked for ties.
TIE_MAX_ISOFORMS = 30
# Seed of the pairing of isoforms of different genes.
TIE_SEED = 3
# Fold over the chance rate where tie_excess turns amber; it must
# match the cut of tie_excess in thresholds.tsv.
TIE_FOLD = 3.0
# Smallest share of genes tied that can turn tie_excess amber.
TIE_SHARE_FLOOR = 0.05
# Largest number of tied pairs kept for the figure of the report.
MAX_EXAMPLE_PAIRS = 200
# SQANTI3 category of the incomplete splice matches.
ISM_CATEGORY = "incomplete-splice_match"


def tied_pairs(first: np.ndarray, second: np.ndarray, need: int
               ) -> np.ndarray:
    """Whether every pair of rows is tied in enough samples.

    Args:
        first: Counts, pairs x samples.
        second: Counts of the other member of every pair.
        need: Smallest number of tied samples.

    Returns:
        Boolean per pair.
    """
    equal = (first == second) & (first >= TIE_MIN)
    result = equal.sum(axis=1) >= need

    return result


def tie_stats(units: Units) -> dict:
    """Share of genes with a tied pair against the chance rate.

    Args:
        units: Binary units of all the samples.

    Returns:
        ``observed`` (share of genes with a tied pair), ``expected``
        (share expected from pairs of isoforms of different genes),
        ``need`` (tied samples needed) and ``pairs`` (counts of the
        two isoforms of up to ``MAX_EXAMPLE_PAIRS`` tied pairs, as
        two arrays pairs x samples).
    """
    need = max(2, math.ceil(TIE_FRACTION * units.y.shape[1]))
    codes, uniques = pd.factorize(units.genes)
    tied = np.zeros(len(uniques), dtype=bool)
    n_pairs = np.zeros(len(uniques))
    examples = []
    order = np.argsort(codes, kind="stable")
    bounds = np.flatnonzero(np.diff(codes[order])) + 1
    for rows in np.split(order, bounds):
        if len(rows) <= TIE_MAX_ISOFORMS:
            left, right = np.triu_indices(len(rows), k=1)
            hits = tied_pairs(units.y[rows[left]], units.y[rows[right]],
                              need)
            tied[codes[rows[0]]] = bool(hits.any())
            n_pairs[codes[rows[0]]] = len(left)
            if hits.any() and len(examples) < MAX_EXAMPLE_PAIRS:
                first_hit = int(np.flatnonzero(hits)[0])
                examples.append((rows[left[first_hit]],
                                 rows[right[first_hit]]))
    # Chance rate: isoforms paired at random across different genes,
    # turned into the chance that a gene with as many pairs is tied.
    rng = np.random.default_rng(TIE_SEED)
    shuffled = rng.permutation(len(units))
    first, second = shuffled[:-1:2], shuffled[1::2]
    other = units.genes[first] != units.genes[second]
    rate = tied_pairs(units.y[first[other]], units.y[second[other]],
                      need).mean()
    expected = float(np.mean(1 - (1 - rate) ** n_pairs))
    index = np.array(examples, dtype=int).reshape(-1, 2)
    result = {"observed": float(tied.mean()), "expected": expected,
              "need": need, "pairs": (units.y[index[:, 0]],
                                      units.y[index[:, 1]])}

    return result


def tie_cut(stats: dict) -> float:
    """Share of genes tied where ``tie_excess`` reaches its cut.

    Args:
        stats: Output of ``tie_stats``.

    Returns:
        ``TIE_FOLD`` times the chance rate, and at least
        ``TIE_SHARE_FLOOR``.
    """
    result = max(TIE_FOLD * stats["expected"], TIE_SHARE_FLOOR)

    return result


def tie_rows(stats: dict) -> list[dict]:
    """Rows of the tied isoforms.

    ``tie_excess`` is the share of genes tied over the chance rate,
    with the rate counted as at least ``TIE_SHARE_FLOOR / TIE_FOLD``:
    it reaches ``TIE_FOLD`` only when the ties exceed both
    ``TIE_FOLD`` times chance and ``TIE_SHARE_FLOOR`` of the genes, so
    a handful of ties in a dataset with almost none by chance (short
    reads) is not flagged.

    Args:
        stats: Output of ``tie_stats``.

    Returns:
        Rows ``tie_genes`` and ``tie_excess``.
    """
    observed, expected = stats["observed"], stats["expected"]
    fold = observed / expected if expected > 0 else math.inf
    excess = observed * TIE_FOLD / tie_cut(stats)
    result = [feature(MODULE, "tie_genes", "dataset", observed,
                      f"genes with two isoforms tied (>= {TIE_MIN}) in "
                      f">= {stats['need']} samples; {expected:.2%} "
                      f"expected from pairs of different genes"),
              feature(MODULE, "tie_excess", "dataset", excess,
                      f"{observed:.1%} of genes tied, {fold:.1f} x the "
                      f"chance rate ({expected:.2%}); amber from "
                      f"{tie_cut(stats):.1%} of genes tied")]

    return result


def info_rows(dataset: Dataset, units: Units) -> list[dict]:
    """Signature metrics without a flag.

    Args:
        dataset: Input dataset.
        units: Binary units of all the samples.

    Returns:
        Rows ``fractional_share``, ``ism_share`` and ``mono_share``.
    """
    values = dataset.counts.to_numpy()
    nonzero = values[values > 0]
    fractional = np.mean(np.abs(nonzero - np.round(nonzero)) > 1e-6)
    rows = [feature(MODULE, "fractional_share", "dataset", fractional,
                    "non-zero counts that are not integers")]
    meta = dataset.meta.loc[units.transcripts]
    if "structural_category" in meta.columns:
        ism = (meta["structural_category"] == ISM_CATEGORY).mean()
        rows.append(feature(MODULE, "ism_share", "dataset", ism,
                            "units classified as incomplete splice "
                            "match by SQANTI3"))
    else:
        rows.append(feature(MODULE, "ism_share", "dataset", None,
                            "needs the column structural_category in "
                            "meta.tsv.gz"))
    if "exons" in meta.columns:
        mono = (pd.to_numeric(meta["exons"], errors="coerce") == 1).mean()
        rows.append(feature(MODULE, "mono_share", "dataset", mono,
                            "units with a single exon"))
    else:
        rows.append(feature(MODULE, "mono_share", "dataset", None,
                            "needs the column exons in meta.tsv.gz"))
    result = rows

    return result


def run(dataset: Dataset, units: Units) -> tuple[list[dict], dict]:
    """All the metrics of the quantifier module.

    Args:
        dataset: Input dataset.
        units: Binary units of all the samples.

    Returns:
        Metric rows and the output of ``tie_stats``.
    """
    stats = tie_stats(units)
    result = (tie_rows(stats) + info_rows(dataset, units), stats)

    return result
