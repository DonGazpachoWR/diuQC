"""
glossary.py

Plain-language names of the metrics of diuQC and what a high or a low
value means for a differential isoform usage (DIU) analysis. Every
metric belongs to a topic; the findings of the report are written per
topic, so that the many summaries of one quantity (for example the
thirty quantiles of rho) give one sentence, not thirty.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import re
from dataclasses import dataclass


@dataclass(frozen=True)
class Topic:
    """What a group of metrics says when it is unusual.

    Attributes:
        title: Short title of the finding.
        high: Meaning of unusually high values ("" if not a concern).
        low: Meaning of unusually low values ("" if not a concern).
        action_high: What to do about high values ("" if nothing).
        action_low: What to do about low values ("" if nothing).
        title_high: Title when the values are high ("" = ``title``).
        title_low: Title when the values are low ("" = ``title``).
    """

    title: str
    high: str
    low: str
    action_high: str = ""
    action_low: str = ""
    title_high: str = ""
    title_low: str = ""

    def title_for(self, is_high: bool) -> str:
        """Title of the finding for one direction.

        Args:
            is_high: Whether the values are unusually high.

        Returns:
            The title of that direction, or the general title.
        """
        specific = self.title_high if is_high else self.title_low
        result = specific or self.title

        return result


@dataclass(frozen=True)
class Entry:
    """Plain-language description of one metric.

    Attributes:
        name: Readable name.
        measures: One sentence on what the metric measures.
        topic: Key of the topic in ``TOPICS``.
    """

    name: str
    measures: str
    topic: str


# Modules of diuQC and their titles, in the order of the report.
MODULE_TITLES = {"design": "Design", "depth": "Depth",
                 "variance": "Variance", "structure": "Hidden structure",
                 "outliers": "Outliers", "genetic": "Genetic effect",
                 "quantifier": "Quantifier", "calibration": "Calibration",
                 "density": "Signal density"}
# Topics of the findings, in the order of the report.
TOPICS = {
    "replicates": Topic(
        "Few replicates",
        "", "There are few replicates per condition: the variance of each "
        "unit is estimated from few samples, so power is low and the "
        "control of false discoveries depends on the model being right.",
        action_low="Add replicates if you can; with fewer than 3 per "
        "condition no DIU method controls false discoveries."),
    "covariates": Topic(
        "Covariate tied to the condition",
        "A recorded covariate is associated with the condition, so its "
        "effect and the effect of the condition cannot be fully "
        "separated. Correcting for an unbalanced covariate can itself "
        "create false differences (Nygaard et al. 2016).", "",
        action_high="Check whether the covariate is a technical batch; "
        "if it is, read the results as condition plus batch and do not "
        "correct for it blindly."),
    "depth_confounding": Topic(
        "Library size differs between conditions",
        "Library sizes differ systematically between the conditions; "
        "units are then deeper in one condition, which changes their "
        "detectability and variance.", "",
        action_high="Check the library sizes in the sample section; "
        "downsampling the deeper condition is one way to compare at the "
        "same depth."),
    "depth": Topic(
        "Sequencing depth of the units",
        "Units are deeper than in most reference partitions.",
        "Units have fewer reads than in most reference partitions: more "
        "of them fall below the filters and their usage is noisier.",
        action_low="More reads per sample would add testable units "
        "(see the saturation curve).",
        title_high="Units deeper than usual",
        title_low="Units shallower than usual"),
    "depth_limited": Topic(
        "Reads or replicates",
        "For most units the sampling noise of the reads is larger than "
        "the variance between replicates: more reads would help them "
        "more than more replicates.",
        "For most units the variance between replicates dominates the "
        "sampling noise of the reads: more replicates would help them "
        "more than more reads.",
        action_high="If you sequence more, prefer deeper libraries.",
        action_low="If you sequence more, prefer more replicates.",
        title_high="Depth limits most units",
        title_low="Replicates limit most units"),
    "universe": Topic(
        "Testable units",
        "Many units can be tested, and the saturation curve is flat or "
        "the universe is large.",
        "Few units can be tested, or the testable universe is still "
        "growing with the reads (not saturated).",
        action_low="More reads per sample would add testable units.",
        title_high="Many testable units",
        title_low="Few testable units or not saturated"),
    "variance": Topic(
        "Variance between replicates",
        "Replicates disagree more than in most reference partitions: "
        "power is lower and units with extra variance can be called if "
        "the method underestimates it.",
        "Replicates agree more than in most reference partitions: power "
        "is higher at the same depth. If the replicates are technical "
        "(the same library or the same individual), the variance "
        "between biological units is underestimated.",
        action_high="Look for a source in the outlier and hidden "
        "structure sections; more replicates help more than more reads.",
        action_low="Check that the replicates are biological.",
        title_high="Replicates disagree more than usual",
        title_low="Replicates agree more than usual"),
    "variance_spread": Topic(
        "Units off the variance trend",
        "A larger share of units than usual has far more variance than "
        "the trend of their depth (heavy tail). Methods that share one "
        "dispersion trend across units can call them.",
        "",
        action_high="Look at the units off the trend in the variance "
        "figure; isoforms with extreme variance often come from "
        "quantification problems."),
    "variance_ratio": Topic(
        "Variance differs between the conditions",
        "One condition is much noisier than the other. Unequal variance "
        "between conditions inflates the false discovery rate "
        "(Soneson and Delorenzi 2013).", "",
        action_high="Check whether one condition has a noisy sample, a "
        "batch or a different tissue composition."),
    "quant_uncertainty": Topic(
        "Quantification uncertainty",
        "The bootstraps of the quantifier disagree more than usual: "
        "part of the variance between samples is uncertainty of the "
        "assignment of reads to isoforms.", ""),
    "outlier_samples": Topic(
        "Outlier sample",
        "At least one sample has a residual variance far above the "
        "others of its condition.", "",
        action_high="Inspect the sample (library, degradation, label); "
        "the appendix repeats the metrics of its condition without it."),
    "dense_signal": Topic(
        "Dense signal in the contrast",
        "A depth stratum has a wide empirical null (sigma* > 1.5) and "
        "a small share of unchanged units (pi0 < 0.7): either many "
        "units change or there is unmodelled variance.", "",
        action_high="An empirical null would hide real changes here; "
        "read the number of calls with care."),
    "structure": Topic(
        "Hidden structure within conditions",
        "The residuals of one condition have more structure than after "
        "permuting the samples: an unrecorded batch, a sample subgroup "
        "or a covariate drives part of the variance.", "",
        action_high="Look at the PCA of the residuals; if a covariate "
        "explains it, add it to design.tsv."),
    "outliers": Topic(
        "Single samples dominate the variance",
        "In more units than usual one sample carries most of the "
        "variance of the condition.", "",
        action_high="Inspect the flagged samples; the recalculation "
        "without them (appendix) shows how much they weigh."),
    "genetic": Topic(
        "Replicates split into two clusters",
        "More units than usual split the replicates of a condition into "
        "two clusters of usage, as a splicing QTL segregating among the "
        "individuals would. A hidden batch or low depth can give the "
        "same pattern, so read it together with the structure section.",
        "",
        action_high="Possible genetic structure among the individuals: "
        "if genotypes are available, add them to design.tsv as "
        "covariates, or use a paired design (the same individuals in "
        "both conditions)."),
    "quantifier": Topic(
        "Tied isoforms",
        "Many more genes than chance explains have two isoforms with "
        "the same count in several samples, a signature of the "
        "quantifier splitting ambiguous reads equally. Tied isoforms "
        "cannot be told apart, and their usage reflects the software "
        "rather than the biology.",
        "",
        action_high="Consider merging tied isoforms or reviewing the "
        "settings of the quantifier."),
    "calibration": Topic(
        "Null splits are not calibrated",
        "Splitting the replicates of one condition in two gives more "
        "small p-values than expected under the binomial model of "
        "diuQC: the variance within the condition is larger or more "
        "heterogeneous than the model assumes.", ""),
    "density": Topic(
        "Signal of the contrast",
        "The null distribution of the contrast is wider than the "
        "theoretical one (sigma* above 1) or many units seem to change; "
        "an empirical null would absorb part of the real changes.",
        "The null distribution of the contrast is narrower than usual "
        "or almost no unit seems to change.",
        title_high="Wide null or dense signal in the contrast",
        title_low="Narrow null in the contrast"),
    "other": Topic("Other", "", ""),
}

# Labels of the depth terciles and of the quantiles of rho.
DEPTH_LABELS = {"0": "shallow units", "1": "mid-depth units",
                "2": "deep units"}
QUANTILE_LABELS = {"50": "median", "90": "90th percentile",
                   "99": "99th percentile"}
# Labels of the strata of rho_q90.
STRATUM_LABELS = {"k2": "genes with 2 isoforms",
                  "k3to5": "genes with 3 to 5 isoforms",
                  "k6plus": "genes with 6 or more isoforms",
                  "dominant": "genes with a dominant isoform",
                  "balanced": "genes without a dominant isoform"}
# Fixed metrics: name, what it measures and topic.
FIXED = {
    "replicates_min": ("Replicates in the smallest condition",
                       "Number of samples of the smallest condition.",
                       "replicates"),
    "depth_confounding": ("Library size against condition",
                          "Rank-biserial correlation of library size "
                          "with the condition (0 = balanced).",
                          "depth_confounding"),
    "universe_mean1": ("Testable units (mean >= 1)",
                       "Isoforms of genes with at least two isoforms "
                       "of mean count >= 1.", "universe"),
    "universe_dm": ("Testable units (DRIMSeq filter)",
                    "Isoforms that pass the default DRIMSeq filter.",
                    "universe"),
    "saturation_75": ("Saturation with 75 % of the reads",
                      "Testable units with 75 % of the reads over all "
                      "of them (1 = saturated).", "universe"),
    "short_detection_ratio": ("Detection of short isoforms",
                              "Detection of isoforms under 1.25 kb "
                              "against longer ones.", "depth"),
    "depth_q25": ("Depth of the units, 25th percentile",
                  "25th percentile of the mean gene total of the units.",
                  "depth"),
    "depth_q50": ("Depth of the units, median",
                  "Median of the mean gene total of the units.", "depth"),
    "depth_q75": ("Depth of the units, 75th percentile",
                  "75th percentile of the mean gene total of the units.",
                  "depth"),
    "depth_limited_share": ("Units limited by depth",
                            "Share of units whose sampling noise "
                            "(1 / depth) exceeds the rho trend.",
                            "depth_limited"),
    "disp_outlier_share": ("Units off the variance trend",
                           "Share of units with rho above the trend "
                           "of their depth (Holm 0.1).",
                           "variance_spread"),
    "rho_ratio": ("Variance ratio between conditions",
                  "Larger over smaller 90th percentile of rho.",
                  "variance_ratio"),
    "infrv_q50": ("Inferential variance (bootstraps)",
                  "Median inferential relative variance of the "
                  "bootstraps.", "quant_uncertainty"),
    "rta_q50": ("Read-to-isoform ambiguity (bootstraps)",
                "Median relative spread of the bootstraps.",
                "quant_uncertainty"),
    "pc1_excess": ("First component of the residuals",
                   "Variance share of the first component over the "
                   "same share after permuting (1 = no structure).",
                   "structure"),
    "n_pcs": ("Components above permutation",
              "Leading components of the residuals above the 95 % "
              "quantile of permutations.", "structure"),
    "loo_top": ("Weight of the most extreme sample",
                "Mean share of the most extreme sample among the units "
                "of highest rho (1 / n = even).", "outliers"),
    "outlier_share": ("Units dominated by one sample",
                      "Share of units where one sample carries more "
                      "than half of the squared residuals.", "outliers"),
    "n_outlier_samples": ("Outlier samples",
                          "Samples whose residual variance is above "
                          "Q3 + 1.5 IQR.", "outlier_samples"),
    "outlier_depth_corr": ("Residual variance against library size",
                           "Spearman correlation of the residual "
                           "variance of a sample with its library "
                           "size.", "other"),
    "bimodal_share": ("Units with two clusters of replicates",
                      "Share of deep units whose replicates split into "
                      "two separated clusters of usage.", "genetic"),
    "null_excess": ("Small p-values in null splits",
                    "Share of p < 0.05 among splits within a condition, "
                    "over 0.05 (1 = calibrated).", "calibration"),
    "tie_genes": ("Genes with tied isoforms",
                  "Share of genes with two isoforms of the same count "
                  "in at least three samples.", "quantifier"),
    "tie_excess": ("Tied genes over chance",
                   "Share of genes with a tied pair over the share "
                   "expected by chance (amber from 3 x and 5 % of "
                   "genes).", "quantifier"),
    "fractional_share": ("Fractional counts",
                         "Share of non-zero counts that are not "
                         "integers (expected with EM quantifiers).",
                         "other"),
    "ism_share": ("Incomplete splice matches",
                  "Share of isoforms classified as ISM by SQANTI.",
                  "other"),
    "mono_share": ("Mono-exonic isoforms",
                   "Share of isoforms with a single exon.", "other"),
    "sigma_max": ("Width of the empirical null (sigma*)",
                  "Largest sigma* of the empirical null of the "
                  "contrast across depth strata (1 = theoretical).",
                  "density"),
    "pi0_min": ("Share of unchanged units (pi0)",
                "Smallest Storey estimate of the share of units that "
                "do not change.", "density"),
    "dense_signal": ("Dense-signal warning",
                     "1 when a depth stratum has sigma* > 1.5 and "
                     "pi0 < 0.7.", "dense_signal"),
}


def describe(metric: str) -> Entry:
    """Plain-language description of a metric.

    Args:
        metric: Metric name of ``qc_features.tsv``.

    Returns:
        Its name, what it measures and its topic; the metric name
        itself under topic ``other`` when it is not known.
    """
    base, _, parameter = metric.partition(":")
    tercile = re.fullmatch(r"rho_q(\d+)_d(\d)", metric)
    tail = re.fullmatch(r"rho_tail_d(\d)", metric)
    stratum = re.fullmatch(r"rho_q90_(k2|k3to5|k6plus|dominant|balanced)",
                           metric)
    if tercile:
        level = QUANTILE_LABELS.get(tercile.group(1), tercile.group(1))
        depth = DEPTH_LABELS.get(tercile.group(2), tercile.group(2))
        entry = Entry(f"rho, {level}, {depth}",
                      f"{level.capitalize()} of the overdispersion rho "
                      f"of the usage among the {depth}.", "variance")
    elif tail:
        depth = DEPTH_LABELS.get(tail.group(1), tail.group(1))
        entry = Entry(f"Spread of rho, {depth}",
                      "99th percentile over median of rho: how much "
                      "the variance differs between units.",
                      "variance_spread")
    elif stratum:
        label = STRATUM_LABELS[stratum.group(1)]
        entry = Entry(f"rho, 90th percentile, {label}",
                      f"90th percentile of rho among the {label}.",
                      "variance")
    elif base == "cramer_v":
        entry = Entry(f"Association of {parameter} with the condition",
                      f"Cramér's V between {parameter} and the "
                      "condition (0 = balanced, 1 = confounded).",
                      "covariates")
    elif base == "cov_excess_r2":
        entry = Entry(f"Residual variance explained by {parameter}",
                      f"Median R² of {parameter} on the residuals "
                      "minus the same with permuted labels.",
                      "structure")
    elif metric in FIXED:
        entry = Entry(*FIXED[metric])
    else:
        entry = Entry(metric, "", "other")
    result = entry

    return result


def scope_label(scope: str) -> str:
    """Readable label of a scope.

    Args:
        scope: Scope of ``qc_features.tsv`` (``dataset``, ``contrast``,
            ``group:A`` or ``group:A/without:S``).

    Returns:
        ``all samples``, ``contrast``, ``A`` or ``A without S``.
    """
    parts = scope.split("/")
    head = parts[0]
    if head == "dataset":
        label = "all samples"
    elif head == "contrast":
        label = "contrast"
    else:
        label = head.removeprefix("group:")
    if len(parts) > 1:
        label += " without " + parts[1].removeprefix("without:")
    result = label

    return result
