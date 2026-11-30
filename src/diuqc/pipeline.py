"""
pipeline.py

Order of the modules of diuQC. Every condition gets its own units and
variance fit; the design, depth, variance, hidden-structure, outlier,
genetic, quantifier and calibration modules work on them without the
contrast, and only the signal-density module tests one condition
against the other. When some samples are outliers, the variance,
hidden-structure and outlier metrics of their condition are measured
again without them (scope ``group:<c>/without:<samples>``), as an
explanation that leaves the original flags untouched. The result
keeps what the figures of the report draw.

Version: 0.2
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from diuqc import (
    calibration,
    density,
    depth,
    design,
    genetic,
    outliers,
    quantifier,
    structure,
    variance,
)
from diuqc.features import feature
from diuqc.flags import add_flags, load_references, load_thresholds
from diuqc.io import Dataset
from diuqc.units import GroupFit, build_units, fit_group

# Smallest number of samples left in a condition to refit it without
# its outliers.
MIN_REFIT = 3


@dataclass
class QcResult:
    """Everything diuQC measures on one dataset.

    Attributes:
        features: One flagged row per metric (``qc_features.tsv``).
        samples: One row per sample (``qc_samples.tsv``).
        fits: Variance fit of every condition.
        pcas: PCA of every condition (None when not computed).
        saturation: Testable units per fraction of the reads.
        null_p: Pooled p-values of the null splits per condition.
        density_table: Empirical null per depth stratum, or None.
        density_z: z-scores of the contrast, or None.
        ties: Tied isoforms (``quantifier.tie_stats``).
        reads: ``short`` or ``long``.
        contrast: The two conditions compared, or None.
    """

    features: pd.DataFrame
    samples: pd.DataFrame
    fits: dict[str, GroupFit]
    pcas: dict[str, dict | None]
    saturation: pd.DataFrame
    null_p: dict[str, np.ndarray | None]
    density_table: pd.DataFrame | None
    reads: str
    contrast: tuple[str, str] | None
    covariates: pd.DataFrame = field(default_factory=pd.DataFrame)
    density_z: np.ndarray | None = None
    ties: dict = field(default_factory=dict)


def resolve_contrast(dataset: Dataset, contrast: tuple[str, str] | None
                     ) -> tuple[str, str] | None:
    """The two conditions compared.

    Args:
        dataset: Input dataset.
        contrast: Conditions given with --contrast, or None.

    Returns:
        The given contrast, the two conditions of the design (in order
        of appearance) when there are two, or None.

    Raises:
        ValueError: If a condition of the contrast is not in the design.
    """
    levels = list(dict.fromkeys(dataset.design["condition"]))
    if contrast is not None:
        unknown = [c for c in contrast if c not in levels]
        if unknown:
            raise ValueError(f"Conditions of --contrast not in "
                             f"design.tsv: {unknown}")
        chosen = contrast
    else:
        chosen = (levels[0], levels[1]) if len(levels) == 2 else None
    result = chosen

    return result


def group_fits(dataset: Dataset) -> dict[str, GroupFit]:
    """Variance fit of every condition on its own units.

    Args:
        dataset: Input dataset.

    Returns:
        Condition -> fit.

    Raises:
        ValueError: If a condition has no testable unit.
    """
    fits = {}
    for condition in dict.fromkeys(dataset.design["condition"]):
        samples = dataset.design.index[dataset.design["condition"]
                                       == condition]
        units = build_units(dataset.counts[samples], dataset.gene_of)
        if len(units) == 0:
            raise ValueError(f"No testable unit in condition {condition}")
        fits[condition] = fit_group(units)
    result = fits

    return result


def refit_rows(dataset: Dataset, fits: dict[str, GroupFit],
               flagged: list[str]) -> list[dict]:
    """Variance, structure and outlier metrics without the outliers.

    Args:
        dataset: Input dataset.
        fits: Variance fit of every condition.
        flagged: Outlier samples.

    Returns:
        Metric rows with scope ``group:<c>/without:<samples>``.
    """
    rows = []
    for condition, fit in fits.items():
        out = [s for s in fit.units.samples if s in flagged]
        left = [s for s in fit.units.samples if s not in flagged]
        if out and len(left) >= MIN_REFIT:
            units = build_units(dataset.counts[left], dataset.gene_of)
            refit = fit_group(units)
            covs = dataset.design.loc[left, dataset.covariates]
            rows += variance.group_rows(refit, condition, out)
            rows += structure.group_rows(refit, condition, covs, out)[0]
            rows += outliers.group_rows(refit, condition, out)
    result = rows

    return result


def run_qc(dataset: Dataset, reads: str,
           contrast: tuple[str, str] | None = None,
           thresholds: pd.DataFrame | None = None,
           references: pd.DataFrame | None = None) -> QcResult:
    """Run every module on one dataset.

    Args:
        dataset: Input dataset.
        reads: ``short`` or ``long``.
        contrast: Conditions given with --contrast, or None.
        thresholds: Cuts of the flags; those of the package when None.
        references: Reference values for the percentiles; those of
            the package when None.

    Returns:
        The result of the QC.
    """
    contrast = resolve_contrast(dataset, contrast)
    fits = group_fits(dataset)
    all_units = build_units(dataset.counts, dataset.gene_of)
    rows = design.run(dataset, contrast)
    depth_rows, curve, samples = depth.run(dataset, fits, reads)
    rows += depth_rows
    rows += variance.run(dataset, fits, contrast, all_units.transcripts)
    pcas = {}
    null_p = {}
    for condition, fit in fits.items():
        covs = dataset.design.loc[fit.units.samples, dataset.covariates]
        structure_rows, pcas[condition] = structure.group_rows(
            fit, condition, covs)
        rows += structure_rows
        rows += outliers.group_rows(fit, condition)
        rows += genetic.group_rows(fit, condition)
        calibration_rows, null_p[condition] = calibration.group_rows(
            fit, condition)
        rows += calibration_rows
    sample_rows, stats_table = outliers.flag_samples(
        outliers.sample_stats(fits), samples["total"])
    rows += sample_rows
    quantifier_rows, ties = quantifier.run(dataset, all_units)
    rows += quantifier_rows
    table = None
    z_values = None
    if contrast is None:
        rows.append(density_grey())
    else:
        chosen = dataset.design.index[dataset.design["condition"]
                                      .isin(contrast)]
        units = build_units(dataset.counts[chosen], dataset.gene_of)
        conditions = dataset.design.loc[chosen, "condition"].to_numpy()
        density_rows, table, z_values = density.run(units, conditions,
                                                    contrast[0])
        rows += density_rows
    flagged = stats_table.index[stats_table["outlier"]].to_list()
    rows += refit_rows(dataset, fits, flagged)
    cuts = thresholds if thresholds is not None else load_thresholds()
    refs = references if references is not None else load_references()
    result = QcResult(features=add_flags(rows, cuts, reads, refs),
                      samples=samples.join(stats_table),
                      fits=fits, pcas=pcas, saturation=curve,
                      null_p=null_p, density_table=table, reads=reads,
                      contrast=contrast,
                      covariates=dataset.design[dataset.covariates],
                      density_z=z_values, ties=ties)

    return result


def density_grey() -> dict:
    """Row of the signal-density module when there is no contrast.

    Returns:
        Grey row ``dense_signal``.
    """
    result = feature(density.MODULE, "dense_signal", "contrast", None,
                     "needs two conditions or --contrast")

    return result
