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

**Status: prototype (0.0.x).** Version 0.1 only diagnoses the data. It
does not recommend methods yet; that comes in a later version, calibrated
on a benchmark of DIU methods.

## Principle

The diagnosis is made before the DIU test and never looks at its result.
Every module works without the condition labels or within each condition
(null splits inside a group), except the signal-density module, which
uses the same quantities as the DIU test itself. This keeps the QC from
becoming a way of picking the method that gives the most calls.

## Input

A folder with:

- `counts.tsv.gz`: isoform x sample counts, with `gene` and `isoform`
  columns (integer or fractional counts);
- `design.tsv`: one row per sample, with `sample`, `group` and optional
  categorical covariates (lot, sex, donor...);
- `meta.tsv.gz` (optional): per-isoform annotation.

Options: `--reads short|long` and, optionally, bootstrap or Gibbs
replicates of the quantification (Salmon, kallisto, oarfish).

## Modules (planned for 0.1)

1. **Design**: replicates per group, balance, pairing and confounding of
   every covariate with the condition.
2. **Depth**: reads per gene, genes that pass the expression filter,
   isoforms per gene, zeros, integer versus fractional counts.
3. **Variance**: overdispersion of the usage per depth stratum and the
   spread of its tail.
4. **Hidden structure**: principal components of the usage against
   permutations and known covariates, and null splits within a group.
5. **Genetic effect**: genes whose usage splits the replicates of a group
   into clusters (sQTL-like).
6. **Quantification artefacts**: tied isoforms, single-sample outliers,
   isoforms that no sample tells apart, dominant isoforms.
7. **Signal density**: proportion of genes with changes and width of the
   empirical null.

Output: `qc_features.tsv` (one row per metric, with a green / yellow / red
flag and its reason) and a short `qc_report.md`.

## Author

Adrian Berenguer-Agustí (I2SysBio-CSIC).
