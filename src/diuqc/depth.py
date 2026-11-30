"""
depth.py

Depth module of diuQC: depth of the binary units per condition, the
testable universe under the standard filters, whether the variance of
the usage is limited by depth or by replicates, saturation under
subsampling, per-sample library summaries and, for long reads, the
detection of short transcripts.

The variance of a usage estimate is proportional to 1 / t + rho, so a
unit with 1 / t above its rho gains more from reads than from
replicates (the analogue of the 5 / CV^2 rule of RNASeqPower, Hart et
al. 2013). The testable universe follows the filter of DRIMSeq in the
DTU workflow of Love et al. (2018): gene total >= 10, isoform count >=
10 and proportion >= 0.1, each in as many samples as the smallest
condition. Kinnex libraries lose transcripts shorter than 1.25 kb
(Wissel et al. 2026).

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
import pandas as pd

from diuqc.features import feature, group_scope
from diuqc.io import Dataset
from diuqc.units import GroupFit, build_units

# Name of the module in the output.
MODULE = "depth"
# Thresholds of the DRIMSeq filter (Love et al. 2018).
DM_GENE = 10
DM_FEATURE = 10
DM_PROP = 0.1
# Fractions of the reads of the saturation curve.
SATURATION_FRACTIONS = (0.25, 0.5, 0.75, 1.0)
# Seed of the binomial thinning.
THIN_SEED = 7
# Length below which long-read libraries lose transcripts (bp).
SHORT_LENGTH = 1250


def dm_filter_units(counts: pd.DataFrame, gene_of: pd.Series,
                    n_small: int) -> pd.Series:
    """Isoforms that pass the DRIMSeq filter, per number of isoforms.

    Args:
        counts: Transcript counts, transcripts x samples.
        gene_of: Gene of every transcript.
        n_small: Size of the smallest condition.

    Returns:
        Number of kept isoforms of every kept transcript (genes with at
        least two kept isoforms only).
    """
    genes = gene_of.reindex(counts.index).to_numpy()
    gene_total = counts.groupby(genes).transform("sum")
    values = counts.to_numpy(float)
    totals = gene_total.to_numpy(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        prop = np.where(totals > 0, values / totals, 0.0)
    keep = (((totals >= DM_GENE).sum(axis=1) >= n_small)
            & ((values >= DM_FEATURE).sum(axis=1) >= n_small)
            & ((prop >= DM_PROP).sum(axis=1) >= n_small))
    kept_genes = pd.Series(genes[keep], index=counts.index[keep])
    n_kept = kept_genes.map(kept_genes.value_counts())
    result = n_kept[n_kept >= 2]

    return result


def universe_rows(dataset: Dataset, counts: pd.DataFrame, n_small: int,
                  scope: str) -> tuple[dict, dict]:
    """Testable units under the mean and DRIMSeq filters.

    Args:
        dataset: Input dataset.
        counts: Counts (all samples, or thinned).
        n_small: Size of the smallest condition.
        scope: Scope label.

    Returns:
        Rows ``universe_mean1`` and ``universe_dm``.
    """
    n_mean = len(build_units(counts, dataset.gene_of))
    n_kept = dm_filter_units(counts, dataset.gene_of, n_small)
    classes = pd.cut(n_kept, [1, 2, 5, np.inf],
                     labels=["2", "3-5", ">=6"]).value_counts()
    detail = ", ".join(f"{k}: {v}" for k, v in classes.items())
    result = (feature(MODULE, "universe_mean1", scope, n_mean,
                      "units of genes with >= 2 isoforms of mean >= 1"),
              feature(MODULE, "universe_dm", scope, len(n_kept),
                      f"units passing the DRIMSeq filter; isoforms per "
                      f"gene {detail}"))

    return result


def saturation(dataset: Dataset, n_small: int) -> pd.DataFrame:
    """Testable units when the reads are subsampled.

    Args:
        dataset: Input dataset.
        n_small: Size of the smallest condition.

    Returns:
        One row per fraction with ``fraction``, ``universe_mean1`` and
        ``universe_dm``.
    """
    rng = np.random.default_rng(THIN_SEED)
    whole = np.round(dataset.counts.to_numpy()).astype(np.int64)
    rows = []
    for fraction in SATURATION_FRACTIONS:
        thinned = pd.DataFrame(rng.binomial(whole, fraction),
                               index=dataset.counts.index,
                               columns=dataset.counts.columns)
        mean_row, dm_row = universe_rows(dataset, thinned, n_small, "")
        rows.append({"fraction": fraction,
                     "universe_mean1": mean_row["value"],
                     "universe_dm": dm_row["value"]})
    result = pd.DataFrame(rows)

    return result


def sample_table(dataset: Dataset) -> pd.DataFrame:
    """Library summaries of every sample, as SARTools.

    Args:
        dataset: Input dataset.

    Returns:
        One row per sample with ``total``, ``zero_fraction`` and
        ``top_gene_share`` (share of the reads in the largest gene).
    """
    counts = dataset.counts
    gene_totals = counts.groupby(dataset.gene_of.to_numpy()).sum()
    total = counts.sum(axis=0)
    result = pd.DataFrame({
        "condition": dataset.design["condition"],
        "total": total,
        "zero_fraction": (counts == 0).mean(axis=0),
        "top_gene_share": gene_totals.max(axis=0) / total.clip(lower=1)})

    return result


def length_detection(dataset: Dataset, reads: str) -> dict:
    """Detection of short against long transcripts.

    Args:
        dataset: Input dataset.
        reads: ``short`` or ``long``.

    Returns:
        Row ``short_detection_ratio``: share of transcripts shorter
        than ``SHORT_LENGTH`` with mean >= 1, over the same share of
        the longer ones.
    """
    if reads != "long":
        row = feature(MODULE, "short_detection_ratio", "dataset", None,
                      "only for long reads")
    elif "length" not in dataset.meta.columns:
        row = feature(MODULE, "short_detection_ratio", "dataset", None,
                      "needs the column length in meta.tsv.gz")
    else:
        length = pd.to_numeric(dataset.meta["length"], errors="coerce")
        detected = dataset.counts.mean(axis=1) >= 1
        short = detected[length < SHORT_LENGTH].mean()
        long_ = detected[length >= SHORT_LENGTH].mean()
        value = short / long_ if long_ > 0 else None
        row = feature(MODULE, "short_detection_ratio", "dataset", value,
                      f"detected (mean >= 1): {short:.1%} of transcripts "
                      f"< {SHORT_LENGTH} bp, {long_:.1%} of longer ones")
    result = row

    return result


def group_rows(fit: GroupFit, condition: str,
               without: list[str] | None = None) -> list[dict]:
    """Depth metrics of the units of one condition.

    Args:
        fit: Variance fit of the condition.
        condition: Condition.
        without: Samples left out of the fit, if any.

    Returns:
        Rows ``depth_q25``, ``depth_q50``, ``depth_q75`` and
        ``depth_limited_share``.
    """
    scope = group_scope(condition, without)
    quartiles = np.quantile(fit.mean_t, (0.25, 0.5, 0.75))
    rows = [feature(MODULE, f"depth_q{level}", scope, value,
                    f"mean gene total of the {len(fit.mean_t)} units")
            for level, value in zip((25, 50, 75), quartiles,
                                    strict=True)]
    limited = float(np.mean(1 / fit.mean_t > fit.trend))
    rows.append(feature(MODULE, "depth_limited_share", scope, limited,
                        "units with 1 / depth above the rho trend: more "
                        "reads would help them more than more "
                        "replicates"))
    result = rows

    return result


def run(dataset: Dataset, fits: dict[str, GroupFit], reads: str
        ) -> tuple[list[dict], pd.DataFrame, pd.DataFrame]:
    """All the metrics of the depth module.

    Args:
        dataset: Input dataset.
        fits: Variance fit of every condition.
        reads: ``short`` or ``long``.

    Returns:
        Metric rows, the saturation table and the per-sample table.
    """
    n_small = int(dataset.design["condition"].value_counts().min())
    rows = list(universe_rows(dataset, dataset.counts, n_small,
                              "dataset"))
    curve = saturation(dataset, n_small)
    full = curve["universe_dm"].iloc[-1]
    at_75 = curve.loc[curve["fraction"] == 0.75, "universe_dm"].iloc[0]
    rows.append(feature(MODULE, "saturation_75", "dataset",
                        at_75 / full if full > 0 else None,
                        "testable units with 75 % of the reads over all "
                        "the reads (1 = saturated)"))
    rows.append(length_detection(dataset, reads))
    for condition, fit in fits.items():
        rows += group_rows(fit, condition)
    result = (rows, curve, sample_table(dataset))

    return result
