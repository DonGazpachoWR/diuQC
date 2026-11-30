# diuqc

Quality control of isoform count data **before** a differential isoform
usage (DIU / DTU) analysis, for short- and long-read RNA-seq.

DIU methods are built and benchmarked under assumptions about the data:
depth, number of replicates, overdispersion of the usage, absence of
hidden batch, little genetic heterogeneity between replicates, and counts
that the quantifier did not distort. When a dataset breaks one of them,
a method can lose its false-discovery control without any visible sign.
`diuqc` measures those properties on the count matrix and reports, for
each one, whether the dataset lies inside the range in which DIU methods
have been shown to behave.

**Status: prototype (0.1).** Version 0.1 only diagnoses the data. It
does not recommend methods yet; that comes in a later version, calibrated
on a benchmark of DIU methods. The cuts of most flags are still empty
(the metrics are reported as `info`) until they are calibrated on the
reference datasets.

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
  `flag` and `reason`;
- `qc_samples.tsv`: one row per sample (library size, zeros, share of the
  largest gene, residual variance, RLE quantiles, fence, outlier);
- `qc_report.md` with its figures in `qc_plots/` (static);
- `qc_report.html`: the same report with interactive figures (plotly,
  embedded, so it opens without a connection; about 5 MB).

Flags: `green`, `amber` and `red` for metrics with cuts; `info` for
metrics without cuts and for the signature of the quantifier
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
| Quantifier | `tie_genes`, `fractional_share`, `ism_share`, `mono_share` | Bambu ties; SQANTI3 |
| Calibration | `null_excess` (null splits, Breheny binomial test) | González & Joly 2013; Breheny et al. 2018 |
| Signal density | `sigma_max`, `pi0_min`, `dense_signal` | Efron 2004; satuRn |

The units are binary (one isoform against the rest of its gene), kept
when the isoform has a mean count of at least 1 and its gene has two or
more kept isoforms. The overdispersion rho is the beta-binomial moment
estimate, and the null-split and signal-density tests use a z test with
the beta-binomial variance of the rho trend.

## Cuts

`src/diuqc/data/thresholds.tsv` holds the cuts per metric and technology
(`reads` = `short`, `long` or `all`). The calibrated cuts are the
largest value among the simulated datasets where DIU methods kept the
FDR (green) and among the real ones (amber); a technology with fewer
than three references uses shared cuts. The real null datasets on which
the methods failed are never used to set the cuts: they are the test of
the flags. `reference_features.tsv` keeps the values of the reference
datasets for the report.

## Author

Adrian Berenguer-Agustí (I2SysBio-CSIC).
