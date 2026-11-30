<p align="center">
  <img src="src/diuqc/data/logo.svg" alt="diuQC logo" width="96">
</p>

# diuQC: Differential Isoform Usage Quality Control

[![Website](https://img.shields.io/badge/website-diuQC-16324f)](https://dongazpachowr.github.io/diuqc/)
[![Example report](https://img.shields.io/badge/example-report-2a6fdb)](https://dongazpachowr.github.io/diuqc/reports/mbrain/qc_report.html)
[![Reading guide](https://img.shields.io/badge/reading-guide-e06a2c)](https://dongazpachowr.github.io/diuqc/guide/)

Quality control of isoform count data **before** a differential isoform
usage (DIU / DTU) analysis, for short- and long-read RNA-seq.

DIU methods are built and benchmarked under assumptions about the data:
depth, number of replicates, overdispersion of the usage, absence of
hidden batch, little genetic heterogeneity between replicates, and counts
that the quantifier did not distort. When a dataset breaks one of them,
a method can lose its false-discovery control without any visible sign.
diuQC measures those properties on the count matrix and reports, for
each one, whether the dataset lies inside the range in which DIU methods
have been shown to behave.

**Status: prototype (0.1).** Version 0.1 only diagnoses the data. It
does not recommend methods yet; that comes in a later version, calibrated
on a benchmark of DIU methods. Only the metrics with cuts from the
literature are coloured; the others are reported as `info` with their
percentile among 810 null partitions of real and simulated datasets
(see [Cuts](#cuts) for why there are no calibrated cuts).

## Principle

The diagnosis is made before the DIU test and never looks at its result.
Every module works without the condition labels or within each condition
(null splits inside a condition), except the signal-density module,
which tests one condition against the other as a DIU method would. This
keeps the QC from becoming a way of picking the method that gives the
most calls.

## Installation

```bash
pip install -e .            # numpy, pandas, scipy, matplotlib, plotly
pip install -e ".[test]"    # adds pytest
```

## Input

A folder with three files (the format of the DIU benchmark):

- `counts.tsv.gz`: transcripts x samples, index column `transcript`,
  integer or fractional counts;
- `design.tsv`: `sample`, `condition` and any number of covariates
  (every other column is a covariate: batch, sex, donor...); at least two
  samples per condition;
- `meta.tsv.gz`: `transcript` and `gene`, and optionally `length`,
  `structural_category` (SQANTI3) and `exons`.

Bootstrap or Gibbs replicates of the quantification (Salmon, kallisto,
oarfish) are optional: a folder with one `<sample>.tsv.gz` per sample,
index column `transcript` and one column per replicate.

## Usage

The command and the Python package are written in lower case (`diuqc`,
`import diuqc`).

```bash
diuqc SET_DIR OUT_DIR --reads short|long [--contrast A,B]
      [--bootstraps DIR] [--thresholds TSV] [--references TSV]
```

`--reads` selects the cuts of the technology and turns on the long-read
metrics. `--contrast` is needed only when the design has more than two
conditions; without it the metrics that compare conditions are grey.

## Output

- `qc_features.tsv`: one row per metric and scope, with `module`,
  `metric`, `scope` (`dataset`, `contrast`, `group:<c>` or
  `group:<c>/without:<samples>`), `value`, `direction` (`high` when large
  values are worse, `low` when small ones are), `green_cut`, `amber_cut`,
  `flag`, `reason` and `ref_percentile` (for the metrics without cuts:
  percentile among the reference null partitions of the same technology
  and kind of scope);
- `qc_samples.tsv`: one row per sample (library size, zeros, share of the
  largest gene, residual variance, RLE quantiles, fence, outlier);
- `qc_report.md` with its figures in `qc_plots/` (static);
- `qc_report.html`: the same report with interactive figures (plotly,
  embedded, so it opens without a connection; about 6.5 MB);
- `qc_guide.html`: the reading guide. For every section of the report
  it explains the idea in plain words (what variance, a batch effect or
  a splicing QTL is) and shows, with simulated data, how each figure of
  the report looks when the data behave as DIU methods expect and how
  it looks when they do not, and what to do then. The guide is also
  embedded in the HTML report: the question-mark button of every tile
  and section opens its chapter in a panel of the same file, so it
  works when the report is opened alone (for example from a sandboxed
  browser or an e-mail attachment).

The HTML report opens with one tile per module: its status (problem,
check, unusual, typical or not run), a headline number and the
findings of the module. The findings follow: what is seen in the
dataset (with the numbers), why it matters for differential isoform
usage and what to do about it (on the data, never which method to use).
A finding comes from a check with a fixed cut that is amber or red, or
from a group of related metrics (for example the quantiles of rho) of
which a fair share lies in the 5 % most extreme of the reference
partitions. Then come the checks with fixed cuts and one section per
module with its figures and a table: one row per metric with a readable
name and what it measures, one column per condition and a small track
with the percentile of every condition among the reference partitions.
Modules with many metrics (depth, variance) show their key metrics and
fold the others, naming those that lie in the 5 % most extreme. Three
figures carry the values typical of the reference partitions, because
real data never look like the ideal: the calibration figure marks the
height of the p-value peak (almost every real dataset has one), the
saturation curve the share of testable units kept with 75 % of the reads
(long-read datasets are never saturated) and the rho figure the share of
units off the trend.
The appendix holds one figure with every percentile, the recalculation
without outlier samples and the full table. The markdown report has the
same structure, with a status table instead of the tiles.

Flags: `green`, `amber` and `red` for metrics with cuts; `info` for
metrics without cuts (with their reference percentile) and for the
signature
of the quantifier
(fractional counts, ISM and mono-exonic isoforms); `grey` for metrics
that could not be computed, with the reason. When a sample is an outlier,
the variance, structure and outlier metrics of its condition are
measured again without it (scope `without:`), as an explanation that does
not change the original flags. There is no global verdict.

## Metrics

| Module | Metrics | Source |
|---|---|---|
| Design | `replicates_min`, `cramer_v:<covariate>`, `depth_confounding` | Soneson & Delorenzi 2013; Nygaard et al. 2016 |
| Depth | `universe_mean1`, `universe_dm`, `saturation_75`, `depth_q25/50/75`, `depth_limited_share`, `short_detection_ratio` | Love et al. 2018; NOISeq; RNASeqPower; Wissel et al. 2026 |
| Variance | `rho_q50/q90/q99/tail_d0..d2`, `rho_q90_k2/k3to5/k6plus/dominant/balanced`, `disp_outlier_share`, `rho_ratio`, `infrv_q50`, `rta_q50` | Soneson et al. 2016; edgeR gof; Zhu et al. 2019; Baldoni et al. 2024 |
| Hidden structure | `pc1_excess`, `n_pcs`, `cov_excess_r2:<covariate>` | Horn 1965; sva; variancePartition |
| Outliers | `loo_top`, `outlier_share`, `n_outlier_samples`, `outlier_depth_corr` | arrayQualityMetrics; Gandolfo & Speed 2018; FRASER 2.0 |
| Genetic effect | `bimodal_share` | sQTL clusters within a condition |
| Quantifier | `tie_genes`, `tie_excess`, `fractional_share`, `ism_share`, `mono_share` | Bambu ties; SQANTI3 |
| Calibration | `null_excess` (null splits, Breheny binomial test) | González & Joly 2013; Breheny et al. 2018 |
| Signal density | `sigma_max`, `pi0_min`, `dense_signal` | Efron 2004; satuRn |

The units are binary (one isoform against the rest of its gene), kept
when the isoform has a mean count of at least 1 and its gene has two or
more kept isoforms. The overdispersion rho is the beta-binomial moment
estimate, and the null-split and signal-density tests use a z test with
the beta-binomial variance of the rho trend.

## Cuts

`src/diuqc/data/thresholds.tsv` holds the cuts per metric and technology
(`reads` = `short`, `long` or `all`). In version 0.1 they all come from
the literature: replicates per condition (Soneson and Delorenzi 2013),
association of a covariate with the condition (Nygaard et al. 2016),
library size confounded with the condition, outlier samples and dense
signal. One more cut is proposed by diuQC: `tie_excess` turns amber
when the genes with two tied isoforms are at least three times the
rate expected by chance and at least 5 % of the genes. A covariate with one level per sample (a donor or sample
identifier) is not evaluable and comes out grey.

The other metrics were meant to get cuts calibrated on the benchmark,
and the attempt is kept in `calibration/` because its result is
negative. Every null partition of 9 families of datasets (Nagura,
Jetzinger, GTEx lung and muscle, three simulations calibrated on GTEx,
liver and placenta, plus DLPFC and mbrain held out) was labelled as
failed when limma or edgeR with `filterByExpr` made at least one call
(810 partitions with at least three replicates per group), and the
failure rate was fitted against every metric by isotonic regression,
validated leaving one family out. No metric separates the partitions
that fail from those that pass: within a family both have the same
values (AUC between 0.4 and 0.6, with a direction that changes between
families), because the metrics describe the dataset while whether a
random split produces calls depends on which samples fall on each side.
Between families the signal follows power rather than data quality
(GTEx, deep and with a median of eight replicates per group, fails in every
partition), and the only metrics consistent within families, the
empirical null of the contrast (`pi0_min`, `sigma_max`), reverse their
direction between them. Requiring 5 or 10 calls instead of one only
concentrates the failures in GTEx. The resulting cuts flagged every
partition as red (sensitivity 1, specificity 0), so they are not
shipped.

`reference_features.tsv.gz` keeps the value of every metric in those
810 partitions (with their family, technology and whether the methods
kept the FDR), and gives the percentiles of the `info` metrics. It is
rebuilt with `calibration/cal_cuts.py`
from the output of `calibration/cal_features.py` on the manifest of
`calibration/build_manifest.py`.

## Author

Adrian Berenguer-Agustí (I2SysBio-CSIC).

## License

MIT (see [LICENSE](LICENSE)).
