"""
quantifier.py

Quantifier-artefact module of diuqc. Version 0.1 only detects the
signature of the quantifier, not its effect on the DIU test. Ties: two
isoforms of a gene with the same count (>= ``TIE_MIN``) in at least
``TIE_FRACTION`` of the samples, as Bambu produces when it splits the
reads of indistinguishable isoforms equally; their rate is compared
with the rate between isoforms of different genes. Fractional counts
(EM quantifiers) and the share of incomplete-splice-match and
mono-exonic isoforms among the units (SQANTI3 classification) are
reported for information.

Version: 0.1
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


def tie_rows(units: Units) -> dict:
    """Share of genes with a tied pair against the chance rate.

    Args:
        units: Binary units of all the samples.

    Returns:
        Row ``tie_genes``.
    """
    need = max(2, math.ceil(TIE_FRACTION * units.y.shape[1]))
    codes, uniques = pd.factorize(units.genes)
    tied = np.zeros(len(uniques), dtype=bool)
    n_pairs = np.zeros(len(uniques))
    order = np.argsort(codes, kind="stable")
    bounds = np.flatnonzero(np.diff(codes[order])) + 1
    for rows in np.split(order, bounds):
        if len(rows) <= TIE_MAX_ISOFORMS:
            left, right = np.triu_indices(len(rows), k=1)
            hits = tied_pairs(units.y[rows[left]], units.y[rows[right]],
                              need)
            tied[codes[rows[0]]] = bool(hits.any())
            n_pairs[codes[rows[0]]] = len(left)
    # Chance rate: isoforms paired at random across different genes,
    # turned into the chance that a gene with as many pairs is tied.
    rng = np.random.default_rng(TIE_SEED)
    shuffled = rng.permutation(len(units))
    first, second = shuffled[:-1:2], shuffled[1::2]
    other = units.genes[first] != units.genes[second]
    rate = tied_pairs(units.y[first[other]], units.y[second[other]],
                      need).mean()
    expected = float(np.mean(1 - (1 - rate) ** n_pairs))
    result = feature(MODULE, "tie_genes", "dataset", tied.mean(),
                     f"genes with two isoforms tied (>= {TIE_MIN}) in "
                     f">= {need} samples; {expected:.2%} expected from "
                     f"pairs of different genes")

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


def run(dataset: Dataset, units: Units) -> list[dict]:
    """All the metrics of the quantifier module.

    Args:
        dataset: Input dataset.
        units: Binary units of all the samples.

    Returns:
        Metric rows.
    """
    result = [tie_rows(units)] + info_rows(dataset, units)

    return result
