# diuQC report: dlpfc_null_n5_r5

*diuQC (Differential Isoform Usage Quality Control) 0.1.0. How to read every section, with simulated good and bad examples: [qc_guide.html](qc_guide.html).*

**Dataset:** dlpfc_null_n5_r5  
**Reads:** long  
**Replicates:** A: 5 · B: 5  
**Contrast:** A vs B  
**Fixed cuts:** 0 red, 3 amber, 3 green  
**References:** 500 long-read null partitions  

## At a glance

| Module | Status | Headline | Note |
|---|---|---|---|
| [Design](#design) | ! Check | Replicates in the smallest condition: 5 | Few replicates; Covariate tied to the condition. |
| [Depth](#depth) | ◆ Unusual | Testable units (mean >= 1): 54243 | Depth limits most units. |
| [Variance](#variance) | ◆ Unusual | rho, median, mid-depth units: A 0.00436 · B 0.00247 | Replicates agree more than usual; Variance differs between the conditions; Units off the variance trend. |
| [Hidden structure](#structure) | ✓ Typical | Components above permutation: A 2 · B 1 | Within the usual range of the references. |
| [Outliers](#outliers) | ! Check | Outlier samples: 1 | Outlier sample. |
| [Genetic effect](#genetic) | ✓ Typical | Units with two clusters of replicates: A 0.00635 · B 0.00302 | Within the usual range of the references. |
| [Quantifier](#quantifier) | ✓ Typical | Genes with tied isoforms: 0.198 | Within the usual range of the references. |
| [Calibration](#calibration) | ✓ Typical | Small p-values in null splits: A 1.84 · B 1.4 | Within the usual range of the references. |
| [Signal density](#density) | ✓ Typical | Width of the empirical null (sigma*): 1.08 | Within the usual range of the references. |

## 1. Findings

### [amber] Few replicates

- *What we see:* Replicates in the smallest condition = 5 (replicates per condition: A: 5, B: 5).
- *Why it matters:* There are few replicates per condition: the variance of each unit is estimated from few samples, so power is low and the control of false discoveries depends on the model being right.
- *What to do:* Add replicates if you can; with fewer than 3 per condition no DIU method controls false discoveries.

### [amber] Covariate tied to the condition

- *What we see:* Association of lot with the condition = 0.548 (Cramér's V with the condition on 10 samples).
- *Why it matters:* A recorded covariate is associated with the condition, so its effect and the effect of the condition cannot be fully separated. Correcting for an unbalanced covariate can itself create false differences (Nygaard et al. 2016).
- *What to do:* Check whether the covariate is a technical batch; if it is, read the results as condition plus batch and do not correct for it blindly.

### [amber] Outlier sample

- *What we see:* Outlier samples = 1 (residual variance above Q3 + 1.5 IQR = 2.43: pt_052_003).
- *Why it matters:* At least one sample has a residual variance far above the others of its condition.
- *What to do:* Inspect the sample (library, degradation, label); the appendix repeats the metrics of its condition without it.

### [unusual] Depth limits most units

- *What we see:* 2 of 2 summaries lie above the 95th percentile of the 500 long-read reference partitions; the most extreme is units limited by depth in A (0.9, percentile > 99).
- *Why it matters:* For most units the sampling noise of the reads is larger than the variance between replicates: more reads would help them more than more replicates.
- *What to do:* If you sequence more, prefer deeper libraries.

### [unusual] Replicates agree more than usual

- *What we see:* 7 of 28 summaries lie below the 5th percentile of the 500 long-read reference partitions; the most extreme is rho, median, deep units in B (0.000643, percentile < 1).
- *Why it matters:* Replicates agree more than in most reference partitions: power is higher at the same depth. If the replicates are technical (the same library or the same individual), the variance between biological units is underestimated.
- *What to do:* Check that the replicates are biological.

### [unusual] Variance differs between the conditions

- *What we see:* Variance ratio between conditions = 1.63 (contrast) lies above the 95th percentile of the 500 long-read reference partitions (percentile > 99).
- *Why it matters:* One condition is much noisier than the other. Unequal variance between conditions inflates the false discovery rate (Soneson and Delorenzi 2013).
- *What to do:* Check whether one condition has a noisy sample, a batch or a different tissue composition.

### [unusual] Units off the variance trend

- *What we see:* 2 of 8 summaries lie above the 95th percentile of the 500 long-read reference partitions; the most extreme is spread of rho, mid-depth units in A (52.2, percentile 98).
- *Why it matters:* A larger share of units than usual has far more variance than the trend of their depth (heavy tail). Methods that share one dispersion trend across units can call them.
- *What to do:* Look at the units off the trend in the variance figure; isoforms with extreme variance often come from quantification problems.

_Red and amber come from fixed cuts of the literature. Unusual means that a group of metrics lies in the 5 % most extreme of the reference null partitions; it describes the dataset and does not predict that a method will fail._

## 2. Checks with fixed cuts ([?](qc_guide.html#cuts))

| Check | Value | Flag | Cuts | Detail |
|---|---:|---|---|---|
| Replicates in the smallest condition | 5 | amber | green >= 7, red < 3 | replicates per condition: A: 5, B: 5 |
| Association of lot with the condition | 0.548 | amber | green <= 0.3, red > 0.7 | Cramér's V with the condition on 10 samples; correcting for an unbalanced covariate can create false differences (Nygaard et al. 2016) |
| Outlier samples | 1 | amber | green <= 0, red > 1 | residual variance above Q3 + 1.5 IQR = 2.43: pt_052_003 |
| Library size against condition | 0.12 | green | green <= 0.5, red > 0.8 | rank-biserial /r/ of library size, Mann-Whitney p = 0.841 |
| Tied genes over chance | 1.06 | green | green <= 3, red > inf | 19.8% of genes tied, 1.1 x the chance rate (18.76%); amber from 56.3% of genes tied |
| Dense-signal warning | 0 | green | green <= 0, red > 1 | 1 when a stratum has sigma* > 1.5 and pi0 < 0.7: an empirical null would hide real changes |

## 3. Design ([?](qc_guide.html#design))

Left: library size of every sample per condition (|r| near 0: balanced). Right: how the samples of each condition spread over the levels of every recorded covariate (Cramér's V near 0: balanced; near 1: the covariate is the condition). These are the checks with fixed cuts.

![Design](qc_plots/design.png)

| Metric | all samples | A vs B |
|---|---:|---:|
| Replicates in the smallest condition | 5 **amber** |  |
| Association of lot with the condition | 0.548 **amber** |  |
| Library size against condition |  | 0.12 **green** |

## 4. Depth ([?](qc_guide.html#depth))

Testable units when the reads are subsampled, as a percentage of the units with all the reads: the DRIMSeq filter (black, used by DIU workflows) and isoforms of mean count >= 1 (grey). A curve that still rises at 100 % means more reads would add units; almost every dataset does. The grey bar at 75 % is the range of the reference partitions of the same technology (5-95 %) and the tick their typical value: a DRIMSeq point below the bar is unusually far from saturation.

![Depth](qc_plots/saturation.png)

| Metric | all samples | A | B |
|---|---:|---:|---:|
| Testable units (mean >= 1) | 54243 (p62) |  |  |
| Testable units (DRIMSeq filter) | 6328 (p43) |  |  |
| Saturation with 75 % of the reads | 0.826 (p41) |  |  |
| Depth of the units, median |  | 132 (p81) | 106 (p58) |
| Units limited by depth |  | 0.9 (**p> 99**) | 0.967 (**p> 99**) |

 3 more metrics of this module are in the appendix.

## 5. Variance ([?](qc_guide.html#variance))

rho is the overdispersion of the usage of an isoform between replicates (0 = only the sampling noise of the reads). Top: each point is a unit; the black line is the trend of rho with depth and the coloured points are units well above it (the interactive figure draws a random sample of the units). The title compares their share with the share typical of the reference partitions and the share that only 5 % of them exceed. Bottom: distribution of rho per condition; a curve shifted to the right is a condition whose replicates disagree more.

![Variance](qc_plots/rho_depth.png)

![Variance](qc_plots/rho_ratio.png)

| Metric | A vs B | A | B |
|---|---:|---:|---:|
| rho, median, mid-depth units |  | 0.00436 (p10) | 0.00247 (**p2**) |
| rho, 90th percentile, mid-depth units |  | 0.0465 (p38) | 0.0295 (p20) |
| Spread of rho, mid-depth units |  | 52.2 (**p98**) | 51.6 (**p98**) |
| Units off the variance trend |  | 0.0448 (p93) | 0.0153 (p44) |
| Variance ratio between conditions | 1.63 (**p> 99**) |  |  |

Also in the 5 % most extreme among the other metrics: rho, median, shallow units (B p2); rho, median, deep units (A p< 1, B p< 1); rho, 90th percentile, deep units (B p< 1); rho, 99th percentile, deep units (B p< 1); rho, 90th percentile, genes with a dominant isoform (B p< 1). 16 more metrics of this module are in the appendix.

## 6. Hidden structure ([?](qc_guide.html#structure))

Principal components of the residuals within each condition. On the right, the share of variance of every component against the 95 % quantile after permuting the samples. A first component a little above the dashed line is normal; the marks at component 1 and the title give how strong it is in a typical reference partition and in the 95th percentile of them.

![Hidden structure](qc_plots/structure.png)

| Metric | A | B |
|---|---:|---:|
| First component of the residuals | 1.26 (p73) | 1.3 (p76) |
| Components above permutation | 2 (p81) | 1 (p41) |
| Residual variance explained by lot | -0.00169 | 0.0736 |

## 7. Outliers ([?](qc_guide.html#outliers))

Left: residuals of every sample (a wide or shifted box is a sample that behaves differently). Right: residual variance against library size; samples above the dashed fence are flagged.

![Outliers](qc_plots/samples.png)

| Metric | all samples | A | B |
|---|---:|---:|---:|
| Weight of the most extreme sample |  | 0.651 (p91) | 0.576 (p51) |
| Units dominated by one sample |  | 0.596 (p48) | 0.557 (p39) |
| Outlier samples | 1 **amber** |  |  |
| Residual variance against library size | -0.733 (p30) |  |  |

## 8. Genetic effect ([?](qc_guide.html#genetic))

Units whose replicates split into two separated clusters of usage, as a segregating splicing QTL would produce. Each row is one of the deepest such units and each point a replicate; a few units split by chance in every dataset.

![Genetic effect](qc_plots/genetic.png)

| Metric | A | B |
|---|---:|---:|
| Units with two clusters of replicates | 0.00635 (p37) | 0.00302 (p18) |

## 9. Quantifier ([?](qc_guide.html#quantifier))

Signature of the quantifier. Left: counts of the two isoforms of tied pairs in every sample; points on the dashed diagonal are exact ties. Right: share of genes with a tied pair against the share expected by chance (pairs of isoforms of different genes). Fractional counts and isoform classes are in the table.

![Quantifier](qc_plots/ties.png)

| Metric | all samples |
|---|---:|
| Genes with tied isoforms | 0.198 (p75) |
| Tied genes over chance | 1.06 **green** |
| Fractional counts | 0 |
| Incomplete splice matches | n/a |
| Mono-exonic isoforms | n/a |

## 10. Calibration ([?](qc_guide.html#calibration))

Each condition is split in two at random many times and tested with the binomial model of diuQC. Without extra variance the p-values are flat at density 1 (dashed line). The binomial model ignores the biological variation between replicates, so almost every real dataset shows a peak near 0: the black marks on the first bar give the height typical of the reference partitions and the height that only 5 % of them exceed.

![Calibration](qc_plots/null_splits.png)

| Metric | A | B |
|---|---:|---:|
| Small p-values in null splits | 1.84 (p74) | 1.4 (p20) |

## 11. Signal density ([?](qc_guide.html#density))

The only module that looks at the difference between the conditions. Left: z-scores of every gene with the theoretical null N(0, 1) (dashed) and the empirical null fitted on the centre (solid). Right: width of the empirical null per depth stratum; a stratum above the red line with few null genes (pi0 < 0.7) raises the dense-signal warning.

![Signal density](qc_plots/density.png)

| Metric | A vs B |
|---|---:|
| Width of the empirical null (sigma*) | 1.08 (p52) |
| Share of unchanged units (pi0) | 0.934 (p61) |
| Dense-signal warning | 0 **green** |

## Appendix

### Where the dataset lies ([?](qc_guide.html#percentiles))

Percentile of every metric without a fixed cut among the reference null partitions of the same technology (one point per condition, black for the whole dataset or the contrast). The shaded ends hold the 5 % most extreme partitions. A percentile describes where the dataset lies; it is not a validated threshold (see the README, section Cuts).

![Where the dataset lies](qc_plots/percentiles.png)

### All metrics

Values in parentheses are percentiles among the reference partitions (pNN).

| metric | scope | value | flag | percentile | reason |
|---|---|---:|---|---:|---|
| replicates_min | dataset | 5 | amber |  | replicates per condition: A: 5, B: 5 |
| cramer_v:lot | dataset | 0.548 | amber |  | Cramér's V with the condition on 10 samples; correcting for an unbalanced covariate can create false differences (Nygaard et al. 2016) |
| depth_confounding | contrast | 0.12 | green |  | rank-biserial /r/ of library size, Mann-Whitney p = 0.841 |
| universe_mean1 | dataset | 54243 | info | 62 | units of genes with >= 2 isoforms of mean >= 1 |
| universe_dm | dataset | 6328 | info | 43 | units passing the DRIMSeq filter; isoforms per gene 2: 4076, 3-5: 2252, >=6: 0 |
| saturation_75 | dataset | 0.826 | info | 41 | testable units with 75 % of the reads over all the reads (1 = saturated) |
| short_detection_ratio | dataset | – | grey |  | needs the column length in meta.tsv.gz |
| depth_q25 | group:A | 48.6 | info | 64 | mean gene total of the 58045 units |
| depth_q50 | group:A | 132 | info | 81 | mean gene total of the 58045 units |
| depth_q75 | group:A | 364 | info | 94 | mean gene total of the 58045 units |
| depth_limited_share | group:A | 0.9 | info | > 99 | units with 1 / depth above the rho trend: more reads would help them more than more replicates |
| depth_q25 | group:B | 37.6 | info | 46 | mean gene total of the 68374 units |
| depth_q50 | group:B | 106 | info | 58 | mean gene total of the 68374 units |
| depth_q75 | group:B | 296 | info | 67 | mean gene total of the 68374 units |
| depth_limited_share | group:B | 0.967 | info | > 99 | units with 1 / depth above the rho trend: more reads would help them more than more replicates |
| rho_q50_d0 | group:A | 0.0177 | info | 31 | 19363 units, depth 2-69 |
| rho_q90_d0 | group:A | 0.192 | info | 36 | 19363 units, depth 2-69 |
| rho_q99_d0 | group:A | 0.666 | info | 40 | 19363 units, depth 2-69 |
| rho_tail_d0 | group:A | 37.7 | info | 76 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d1 | group:A | 0.00436 | info | 10 | 19366 units, depth 69-244 |
| rho_q90_d1 | group:A | 0.0465 | info | 38 | 19366 units, depth 69-244 |
| rho_q99_d1 | group:A | 0.228 | info | 38 | 19366 units, depth 69-244 |
| rho_tail_d1 | group:A | 52.2 | info | 98 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d2 | group:A | 0.001 | info | < 1 | 19316 units, depth 245-18322 |
| rho_q90_d2 | group:A | 0.0162 | info | 19 | 19316 units, depth 245-18322 |
| rho_q99_d2 | group:A | 0.107 | info | 37 | 19316 units, depth 245-18322 |
| rho_tail_d2 | group:A | 107 | info | 93 | q99 / q50 of rho: spread of the variance between units |
| rho_q90_k2 | group:A | 0.436 | info | 76 | 2038 units |
| rho_q90_k3to5 | group:A | 0.211 | info | 72 | 9844 units |
| rho_q90_k6plus | group:A | 0.0492 | info | 38 | 46163 units |
| rho_q90_dominant | group:A | 0.0497 | info | 19 | 10268 units |
| rho_q90_balanced | group:A | 0.0864 | info | 38 | 47777 units |
| disp_outlier_share | group:A | 0.0448 | info | 93 | 2599 units off the rho trend (Holm 0.1) |
| rho_q50_d0 | group:B | 0.00675 | info | 2 | 22813 units, depth 2-54 |
| rho_q90_d0 | group:B | 0.127 | info | 18 | 22813 units, depth 2-54 |
| rho_q99_d0 | group:B | 0.51 | info | 21 | 22813 units, depth 2-54 |
| rho_tail_d0 | group:B | 75.6 | info | 93 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d1 | group:B | 0.00247 | info | 2 | 22776 units, depth 54-203 |
| rho_q90_d1 | group:B | 0.0295 | info | 20 | 22776 units, depth 54-203 |
| rho_q99_d1 | group:B | 0.128 | info | 36 | 22776 units, depth 54-203 |
| rho_tail_d1 | group:B | 51.6 | info | 98 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d2 | group:B | 0.000643 | info | < 1 | 22785 units, depth 203-23013 |
| rho_q90_d2 | group:B | 0.0088 | info | < 1 | 22785 units, depth 203-23013 |
| rho_q99_d2 | group:B | 0.0555 | info | < 1 | 22785 units, depth 203-23013 |
| rho_tail_d2 | group:B | 86.3 | info | 85 | q99 / q50 of rho: spread of the variance between units |
| rho_q90_k2 | group:B | 0.284 | info | 51 | 3326 units |
| rho_q90_k3to5 | group:B | 0.121 | info | 42 | 13528 units |
| rho_q90_k6plus | group:B | 0.0289 | info | 10 | 51520 units |
| rho_q90_dominant | group:B | 0.0249 | info | < 1 | 12186 units |
| rho_q90_balanced | group:B | 0.0547 | info | 21 | 56188 units |
| disp_outlier_share | group:B | 0.0153 | info | 44 | 1046 units off the rho trend (Holm 0.1) |
| rho_ratio | contrast | 1.63 | info | > 99 | q90 of rho A: 0.0805, B: 0.0493; unequal variance between conditions inflates the FDR (Soneson and Delorenzi 2013) |
| infrv_q50 | dataset | – | grey |  | needs bootstrap or Gibbs replicates |
| rta_q50 | dataset | – | grey |  | needs bootstrap or Gibbs replicates |
| pc1_excess | group:A | 1.26 | info | 73 | first component carries 31.9% of the residual variance (1 = as after permuting) |
| n_pcs | group:A | 2 | info | 81 | components above the 95% quantile of 20 permutations |
| cov_excess_r2:lot | group:A | -0.00169 | info |  | median R^2 0.496 against 0.497 with permuted labels |
| loo_top | group:A | 0.651 | info | 91 | mean share of the most extreme sample in the top decile of rho (1 / n = 0.20) |
| outlier_share | group:A | 0.596 | info | 48 | units where one sample carries more than 50% of the squared residuals |
| bimodal_share | group:A | 0.00635 | info | 37 | 192 of 30220 units with depth >= 20 split the samples into two clusters |
| null_excess | group:A | 1.84 | info | 74 | 10 null splits of 5 replicates; Breheny binomial test p < 0.05 in 10 (median p = 3.8e-32) |
| pc1_excess | group:B | 1.3 | info | 76 | first component carries 32.8% of the residual variance (1 = as after permuting) |
| n_pcs | group:B | 1 | info | 41 | components above the 95% quantile of 20 permutations |
| cov_excess_r2:lot | group:B | 0.0736 | info |  | median R^2 0.237 against 0.164 with permuted labels |
| loo_top | group:B | 0.576 | info | 51 | mean share of the most extreme sample in the top decile of rho (1 / n = 0.20) |
| outlier_share | group:B | 0.557 | info | 39 | units where one sample carries more than 50% of the squared residuals |
| bimodal_share | group:B | 0.00302 | info | 18 | 148 of 49020 units with depth >= 20 split the samples into two clusters |
| null_excess | group:B | 1.4 | info | 20 | 10 null splits of 5 replicates; Breheny binomial test p < 0.05 in 7 (median p = 2.3e-08) |
| n_outlier_samples | dataset | 1 | amber |  | residual variance above Q3 + 1.5 IQR = 2.43: pt_052_003 |
| outlier_depth_corr | dataset | -0.733 | info | 30 | Spearman correlation of the residual variance with the library size |
| tie_genes | dataset | 0.198 | info | 75 | genes with two isoforms tied (>= 2) in >= 3 samples; 18.76% expected from pairs of different genes |
| tie_excess | dataset | 1.06 | green |  | 19.8% of genes tied, 1.1 x the chance rate (18.76%); amber from 56.3% of genes tied |
| fractional_share | dataset | 0 | info |  | non-zero counts that are not integers |
| ism_share | dataset | – | grey |  | needs the column structural_category in meta.tsv.gz |
| mono_share | dataset | – | grey |  | needs the column exons in meta.tsv.gz |
| sigma_max | contrast | 1.08 | info | 52 | largest sigma* of the empirical null; 3 depth strata of 7049 genes |
| pi0_min | contrast | 0.934 | info | 61 | smallest Storey null fraction; 3 depth strata of 7049 genes |
| dense_signal | contrast | 0 | green |  | 1 when a stratum has sigma* > 1.5 and pi0 < 0.7: an empirical null would hide real changes |
| rho_q50_d0 | group:A/without:pt_052_003 | 0.00799 | info | 4 | 25336 units, depth 2-60 |
| rho_q90_d0 | group:A/without:pt_052_003 | 0.16 | info | 31 | 25336 units, depth 2-60 |
| rho_q99_d0 | group:A/without:pt_052_003 | 0.65 | info | 39 | 25336 units, depth 2-60 |
| rho_tail_d0 | group:A/without:pt_052_003 | 81.3 | info | 94 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d1 | group:A/without:pt_052_003 | 0.0026 | info | 2 | 25205 units, depth 60-219 |
| rho_q90_d1 | group:A/without:pt_052_003 | 0.0332 | info | 27 | 25205 units, depth 60-219 |
| rho_q99_d1 | group:A/without:pt_052_003 | 0.156 | info | 38 | 25205 units, depth 60-219 |
| rho_tail_d1 | group:A/without:pt_052_003 | 60.1 | info | > 99 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d2 | group:A/without:pt_052_003 | 0.000628 | info | < 1 | 25254 units, depth 219-19452 |
| rho_q90_d2 | group:A/without:pt_052_003 | 0.0102 | info | < 1 | 25254 units, depth 219-19452 |
| rho_q99_d2 | group:A/without:pt_052_003 | 0.0633 | info | 6 | 25254 units, depth 219-19452 |
| rho_tail_d2 | group:A/without:pt_052_003 | 101 | info | 91 | q99 / q50 of rho: spread of the variance between units |
| rho_q90_k2 | group:A/without:pt_052_003 | 0.388 | info | 74 | 3374 units |
| rho_q90_k3to5 | group:A/without:pt_052_003 | 0.165 | info | 56 | 13911 units |
| rho_q90_k6plus | group:A/without:pt_052_003 | 0.0329 | info | 20 | 58510 units |
| rho_q90_dominant | group:A/without:pt_052_003 | 0.03 | info | < 1 | 12842 units |
| rho_q90_balanced | group:A/without:pt_052_003 | 0.0643 | info | 32 | 62953 units |
| disp_outlier_share | group:A/without:pt_052_003 | 0.0155 | info | 45 | 1175 units off the rho trend (Holm 0.1) |
| pc1_excess | group:A/without:pt_052_003 | 1.17 | info | 60 | first component carries 39.3% of the residual variance (1 = as after permuting) |
| n_pcs | group:A/without:pt_052_003 | 1 | info | 41 | components above the 95% quantile of 20 permutations |
| cov_excess_r2:lot | group:A/without:pt_052_003 | 0.0593 | info |  | median R^2 0.789 against 0.729 with permuted labels |
| loo_top | group:A/without:pt_052_003 | 0.616 | info | 72 | mean share of the most extreme sample in the top decile of rho (1 / n = 0.25) |
| outlier_share | group:A/without:pt_052_003 | 0.694 | info | 66 | units where one sample carries more than 50% of the squared residuals |
