# diuQC report: mbrain_cerebellum_null_n5_r5

*diuQC (Differential Isoform Usage Quality Control) 0.1.0. How to read every section, with simulated good and bad examples: [qc_guide.html](qc_guide.html).*

**Dataset:** mbrain_cerebellum_null_n5_r5  
**Reads:** long  
**Replicates:** A: 5 · B: 5  
**Contrast:** A vs B  
**Fixed cuts:** 0 red, 2 amber, 4 green  
**References:** 430 long-read null partitions  

## At a glance

| Module | Status | Headline | Note |
|---|---|---|---|
| [Design](#design) | ! Check | Replicates in the smallest condition: 5 | Few replicates. |
| [Depth](#depth) | ◆ Unusual | Testable units (mean >= 1): 12119 | Few testable units or not saturated; Units shallower than usual. |
| [Variance](#variance) | ◆ Unusual | rho, median, mid-depth units: A 0.0578 · B 0.059 | Replicates disagree more than usual. |
| [Hidden structure](#structure) | ✓ Typical | Components above permutation: A 2 · B 1 | Within the usual range of the references. |
| [Outliers](#outliers) | ✓ Typical | Outlier samples: 0 | Within the usual range of the references. |
| [Genetic effect](#genetic) | ✓ Typical | Units with two clusters of replicates: A 0.0484 · B 0.0545 | Within the usual range of the references. |
| [Quantifier](#quantifier) | ! Check | Genes with tied isoforms: 0.298 | Tied isoforms. |
| [Calibration](#calibration) | ◆ Unusual | Small p-values in null splits: A 2.02 · B 2.16 | Null splits are not calibrated. |
| [Signal density](#density) | ✓ Typical | Width of the empirical null (sigma*): 0.979 | Within the usual range of the references. |

## 1. Findings

### [amber] Few replicates

- *What we see:* Replicates in the smallest condition = 5 (replicates per condition: A: 5, B: 5).
- *Why it matters:* There are few replicates per condition: the variance of each unit is estimated from few samples, so power is low and the control of false discoveries depends on the model being right.
- *What to do:* Add replicates if you can; with fewer than 3 per condition no DIU method controls false discoveries.

### [amber] Tied isoforms

- *What we see:* Tied genes over chance = 17 (29.8% of genes tied, 17.0 x the chance rate (1.75%)).
- *Why it matters:* Many more genes than chance explains have two isoforms with the same count in several samples, a signature of the quantifier splitting ambiguous reads equally. Tied isoforms cannot be told apart, and their usage reflects the software rather than the biology.
- *What to do:* Consider merging tied isoforms or reviewing the settings of the quantifier.

### [unusual] Few testable units or not saturated

- *What we see:* 3 of 3 summaries lie below the 5th percentile of the 430 long-read reference partitions; the most extreme is testable units (drimseq filter) in all samples (1604, percentile < 1).
- *Why it matters:* Few units can be tested, or the testable universe is still growing with the reads (not saturated).
- *What to do:* More reads per sample would add testable units.

### [unusual] Replicates disagree more than usual

- *What we see:* 26 of 28 summaries lie above the 95th percentile of the 430 long-read reference partitions; the most extreme is rho, 90th percentile, shallow units in A (0.501, percentile > 99).
- *Why it matters:* Replicates disagree more than in most reference partitions: power is lower and units with extra variance can be called if the method underestimates it.
- *What to do:* Look for a source in the outlier and hidden structure sections; more replicates help more than more reads.

### [unusual] Units shallower than usual

- *What we see:* 4 of 6 summaries lie below the 5th percentile of the 430 long-read reference partitions; the most extreme is depth of the units, 25th percentile in B (13.2, percentile 1).
- *Why it matters:* Units have fewer reads than in most reference partitions: more of them fall below the filters and their usage is noisier.
- *What to do:* More reads per sample would add testable units (see the saturation curve).

### [unusual] Tied isoforms

- *What we see:* Genes with tied isoforms = 0.298 (all samples) lies above the 95th percentile of the 430 long-read reference partitions (percentile 98).
- *Why it matters:* Many more genes than chance explains have two isoforms with the same count in several samples, a signature of the quantifier splitting ambiguous reads equally. Tied isoforms cannot be told apart, and their usage reflects the software rather than the biology.
- *What to do:* Consider merging tied isoforms or reviewing the settings of the quantifier.

### [unusual] Null splits are not calibrated

- *What we see:* 2 of 2 summaries lie above the 95th percentile of the 430 long-read reference partitions; the most extreme is small p-values in null splits in B (2.16, percentile 97).
- *Why it matters:* Splitting the replicates of one condition in two gives more small p-values than expected under the binomial model of diuQC: the variance within the condition is larger or more heterogeneous than the model assumes.

_Red and amber come from fixed cuts of the literature. Unusual means that a group of metrics lies in the 5 % most extreme of the reference null partitions; it describes the dataset and does not predict that a method will fail._

## 2. Checks with fixed cuts ([?](qc_guide.html#cuts))

| Check | Value | Flag | Cuts | Detail |
|---|---:|---|---|---|
| Replicates in the smallest condition | 5 | amber | green >= 7, red < 3 | replicates per condition: A: 5, B: 5 |
| Tied genes over chance | 17 | amber | green <= 3, red > inf | 29.8% of genes tied, 17.0 x the chance rate (1.75%); amber from 5.3% of genes tied |
| Association of sex with the condition | 0.2 | green | green <= 0.3, red > 0.7 | Cramér's V with the condition on 10 samples |
| Library size against condition | 0.2 | green | green <= 0.5, red > 0.8 | rank-biserial /r/ of library size, Mann-Whitney p = 0.69 |
| Outlier samples | 0 | green | green <= 0, red > 1 | residual variance above Q3 + 1.5 IQR = 3.09: none |
| Dense-signal warning | 0 | green | green <= 0, red > 1 | 1 when a stratum has sigma* > 1.5 and pi0 < 0.7: an empirical null would hide real changes |

## 3. Design ([?](qc_guide.html#design))

Left: library size of every sample per condition (|r| near 0: balanced). Right: how the samples of each condition spread over the levels of every recorded covariate (Cramér's V near 0: balanced; near 1: the covariate is the condition). These are the checks with fixed cuts.

![Design](qc_plots/design.png)

| Metric | all samples | A vs B |
|---|---:|---:|
| Replicates in the smallest condition | 5 **amber** |  |
| Association of sex with the condition | 0.2 **green** |  |
| Association of mouse with the condition | n/a |  |
| Library size against condition |  | 0.2 **green** |

## 4. Depth ([?](qc_guide.html#depth))

Testable units when the reads are subsampled, as a percentage of the units with all the reads: the DRIMSeq filter (black, used by DIU workflows) and isoforms of mean count >= 1 (grey). A curve that still rises at 100 % means more reads would add units; almost every dataset does. The grey bar at 75 % is the range of the reference partitions of the same technology (5-95 %) and the tick their typical value: a DRIMSeq point below the bar is unusually far from saturation.

![Depth](qc_plots/saturation.png)

| Metric | all samples | A | B |
|---|---:|---:|---:|
| Testable units (mean >= 1) | 12119 (**p1**) |  |  |
| Testable units (DRIMSeq filter) | 1604 (**p< 1**) |  |  |
| Saturation with 75 % of the reads | 0.699 (**p< 1**) |  |  |
| Depth of the units, median |  | 27 (**p4**) | 26 (**p3**) |
| Units limited by depth |  | 0.0418 (p20) | 0.0387 (p19) |

Also in the 5 % most extreme among the other metrics: Depth of the units, 25th percentile (A p3, B p1). 3 more metrics of this module are in the appendix.

## 5. Variance ([?](qc_guide.html#variance))

rho is the overdispersion of the usage of an isoform between replicates (0 = only the sampling noise of the reads). Top: each point is a unit; the black line is the trend of rho with depth and the coloured points are units well above it (the interactive figure draws a random sample of the units). The title compares their share with the share typical of the reference partitions and the share that only 5 % of them exceed. Bottom: distribution of rho per condition; a curve shifted to the right is a condition whose replicates disagree more.

![Variance](qc_plots/rho_depth.png)

![Variance](qc_plots/rho_ratio.png)

| Metric | A vs B | A | B |
|---|---:|---:|---:|
| rho, median, mid-depth units |  | 0.0578 (**p> 99**) | 0.059 (**p> 99**) |
| rho, 90th percentile, mid-depth units |  | 0.404 (**p> 99**) | 0.424 (**p> 99**) |
| Spread of rho, mid-depth units |  | 15.1 (p39) | 14.9 (p38) |
| Units off the variance trend |  | 0.0334 (p79) | 0.0397 (p85) |
| Variance ratio between conditions | 1.03 (p23) |  |  |

Also in the 5 % most extreme among the other metrics: rho, median, shallow units (A p97, B p98); rho, 90th percentile, shallow units (A p> 99, B p> 99); rho, 99th percentile, shallow units (A p> 99, B p> 99); rho, 99th percentile, mid-depth units (A p> 99, B p> 99); rho, 90th percentile, deep units (A p> 99, B p> 99); rho, 99th percentile, deep units (A p99, B p> 99); rho, 90th percentile, genes with 2 isoforms (A p97, B p98); rho, 90th percentile, genes with 3 to 5 isoforms (A p> 99, B p> 99); rho, 90th percentile, genes with 6 or more isoforms (A p> 99, B p> 99); rho, 90th percentile, genes with a dominant isoform (A p> 99, B p> 99); rho, 90th percentile, genes without a dominant isoform (A p> 99, B p> 99). 16 more metrics of this module are in the appendix.

## 6. Hidden structure ([?](qc_guide.html#structure))

Principal components of the residuals within each condition. On the right, the share of variance of every component against the 95 % quantile after permuting the samples. A first component a little above the dashed line is normal; the marks at component 1 and the title give how strong it is in a typical reference partition and in the 95th percentile of them.

![Hidden structure](qc_plots/structure.png)

| Metric | A | B |
|---|---:|---:|
| First component of the residuals | 1.03 (p19) | 1.18 (p49) |
| Components above permutation | 2 (p75) | 1 (p36) |
| Residual variance explained by sex | -0.00762 | -0.0143 |
| Residual variance explained by mouse | n/a | n/a |

## 7. Outliers ([?](qc_guide.html#outliers))

Left: residuals of every sample (a wide or shifted box is a sample that behaves differently). Right: residual variance against library size; samples above the dashed fence are flagged.

![Outliers](qc_plots/samples.png)

| Metric | all samples | A | B |
|---|---:|---:|---:|
| Weight of the most extreme sample |  | 0.544 (p32) | 0.577 (p56) |
| Units dominated by one sample |  | 0.515 (p33) | 0.521 (p33) |
| Outlier samples | 0 **green** |  |  |
| Residual variance against library size | -0.782 (p18) |  |  |

## 8. Genetic effect ([?](qc_guide.html#genetic))

Units whose replicates split into two separated clusters of usage, as a segregating splicing QTL would produce. Each row is one of the deepest such units and each point a replicate; a few units split by chance in every dataset.

![Genetic effect](qc_plots/genetic.png)

| Metric | A | B |
|---|---:|---:|
| Units with two clusters of replicates | 0.0484 (p74) | 0.0545 (p76) |

## 9. Quantifier ([?](qc_guide.html#quantifier))

Signature of the quantifier. Left: counts of the two isoforms of tied pairs in every sample; points on the dashed diagonal are exact ties. Right: share of genes with a tied pair against the share expected by chance (pairs of isoforms of different genes). Fractional counts and isoform classes are in the table.

![Quantifier](qc_plots/ties.png)

| Metric | all samples |
|---|---:|
| Genes with tied isoforms | 0.298 (**p98**) |
| Tied genes over chance | 17 **amber** |
| Fractional counts | 0 |
| Incomplete splice matches | n/a |
| Mono-exonic isoforms | n/a |

## 10. Calibration ([?](qc_guide.html#calibration))

Each condition is split in two at random many times and tested with the binomial model of diuQC. Without extra variance the p-values are flat at density 1 (dashed line). The binomial model ignores the biological variation between replicates, so almost every real dataset shows a peak near 0: the black marks on the first bar give the height typical of the reference partitions and the height that only 5 % of them exceed.

![Calibration](qc_plots/null_splits.png)

| Metric | A | B |
|---|---:|---:|
| Small p-values in null splits | 2.02 (**p96**) | 2.16 (**p97**) |

## 11. Signal density ([?](qc_guide.html#density))

The only module that looks at the difference between the conditions. Left: z-scores of every gene with the theoretical null N(0, 1) (dashed) and the empirical null fitted on the centre (solid). Right: width of the empirical null per depth stratum; a stratum above the red line with few null genes (pi0 < 0.7) raises the dense-signal warning.

![Signal density](qc_plots/density.png)

| Metric | A vs B |
|---|---:|
| Width of the empirical null (sigma*) | 0.979 (p8) |
| Share of unchanged units (pi0) | 0.961 (p82) |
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
| cramer_v:sex | dataset | 0.2 | green |  | Cramér's V with the condition on 10 samples |
| cramer_v:mouse | dataset | – | grey |  | not evaluable (one level per sample): association with the condition on 10 samples |
| depth_confounding | contrast | 0.2 | green |  | rank-biserial /r/ of library size, Mann-Whitney p = 0.69 |
| universe_mean1 | dataset | 12119 | info | 1 | units of genes with >= 2 isoforms of mean >= 1 |
| universe_dm | dataset | 1604 | info | < 1 | units passing the DRIMSeq filter; isoforms per gene 2: 1332, 3-5: 266, >=6: 6 |
| saturation_75 | dataset | 0.699 | info | < 1 | testable units with 75 % of the reads over all the reads (1 = saturated) |
| short_detection_ratio | dataset | – | grey |  | needs the column length in meta.tsv.gz |
| depth_q25 | group:A | 13.8 | info | 3 | mean gene total of the 14775 units |
| depth_q50 | group:A | 27 | info | 4 | mean gene total of the 14775 units |
| depth_q75 | group:A | 67.2 | info | 15 | mean gene total of the 14775 units |
| depth_limited_share | group:A | 0.0418 | info | 20 | units with 1 / depth above the rho trend: more reads would help them more than more replicates |
| depth_q25 | group:B | 13.2 | info | 1 | mean gene total of the 12230 units |
| depth_q50 | group:B | 26 | info | 3 | mean gene total of the 12230 units |
| depth_q75 | group:B | 63 | info | 11 | mean gene total of the 12230 units |
| depth_limited_share | group:B | 0.0387 | info | 19 | units with 1 / depth above the rho trend: more reads would help them more than more replicates |
| rho_q50_d0 | group:A | 0.102 | info | 97 | 4962 units, depth 2-17 |
| rho_q90_d0 | group:A | 0.501 | info | > 99 | 4962 units, depth 2-17 |
| rho_q99_d0 | group:A | 1.12 | info | > 99 | 4962 units, depth 2-17 |
| rho_tail_d0 | group:A | 11 | info | 17 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d1 | group:A | 0.0578 | info | > 99 | 4897 units, depth 18-47 |
| rho_q90_d1 | group:A | 0.404 | info | > 99 | 4897 units, depth 18-47 |
| rho_q99_d1 | group:A | 0.873 | info | > 99 | 4897 units, depth 18-47 |
| rho_tail_d1 | group:A | 15.1 | info | 39 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d2 | group:A | 0.00728 | info | 66 | 4916 units, depth 47-13613 |
| rho_q90_d2 | group:A | 0.152 | info | > 99 | 4916 units, depth 47-13613 |
| rho_q99_d2 | group:A | 0.641 | info | 99 | 4916 units, depth 47-13613 |
| rho_tail_d2 | group:A | 88 | info | 89 | q99 / q50 of rho: spread of the variance between units |
| rho_q90_k2 | group:A | 0.485 | info | 97 | 5944 units |
| rho_q90_k3to5 | group:A | 0.308 | info | > 99 | 7573 units |
| rho_q90_k6plus | group:A | 0.164 | info | > 99 | 1258 units |
| rho_q90_dominant | group:A | 0.312 | info | > 99 | 5010 units |
| rho_q90_balanced | group:A | 0.412 | info | > 99 | 9765 units |
| disp_outlier_share | group:A | 0.0334 | info | 79 | 494 units off the rho trend (Holm 0.1) |
| rho_q50_d0 | group:B | 0.106 | info | 98 | 4128 units, depth 2-16 |
| rho_q90_d0 | group:B | 0.542 | info | > 99 | 4128 units, depth 2-16 |
| rho_q99_d0 | group:B | 1.09 | info | > 99 | 4128 units, depth 2-16 |
| rho_tail_d0 | group:B | 10.3 | info | 15 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d1 | group:B | 0.059 | info | > 99 | 4032 units, depth 17-44 |
| rho_q90_d1 | group:B | 0.424 | info | > 99 | 4032 units, depth 17-44 |
| rho_q99_d1 | group:B | 0.88 | info | > 99 | 4032 units, depth 17-44 |
| rho_tail_d1 | group:B | 14.9 | info | 38 | q99 / q50 of rho: spread of the variance between units |
| rho_q50_d2 | group:B | 0.0086 | info | 69 | 4070 units, depth 44-9089 |
| rho_q90_d2 | group:B | 0.187 | info | > 99 | 4070 units, depth 44-9089 |
| rho_q99_d2 | group:B | 0.664 | info | > 99 | 4070 units, depth 44-9089 |
| rho_tail_d2 | group:B | 77.2 | info | 86 | q99 / q50 of rho: spread of the variance between units |
| rho_q90_k2 | group:B | 0.511 | info | 98 | 4958 units |
| rho_q90_k3to5 | group:B | 0.333 | info | > 99 | 6224 units |
| rho_q90_k6plus | group:B | 0.15 | info | > 99 | 1048 units |
| rho_q90_dominant | group:B | 0.345 | info | > 99 | 4143 units |
| rho_q90_balanced | group:B | 0.431 | info | > 99 | 8087 units |
| disp_outlier_share | group:B | 0.0397 | info | 85 | 486 units off the rho trend (Holm 0.1) |
| rho_ratio | contrast | 1.03 | info | 23 | q90 of rho A: 0.392, B: 0.405; unequal variance between conditions inflates the FDR (Soneson and Delorenzi 2013) |
| infrv_q50 | dataset | – | grey |  | needs bootstrap or Gibbs replicates |
| rta_q50 | dataset | – | grey |  | needs bootstrap or Gibbs replicates |
| pc1_excess | group:A | 1.03 | info | 19 | first component carries 26.1% of the residual variance (1 = as after permuting) |
| n_pcs | group:A | 2 | info | 75 | components above the 95% quantile of 20 permutations |
| cov_excess_r2:sex | group:A | -0.00762 | info |  | median R^2 0.167 against 0.174 with permuted labels |
| cov_excess_r2:mouse | group:A | – | grey |  | every sample has its own level |
| loo_top | group:A | 0.544 | info | 32 | mean share of the most extreme sample in the top decile of rho (1 / n = 0.20) |
| outlier_share | group:A | 0.515 | info | 33 | units where one sample carries more than 50% of the squared residuals |
| bimodal_share | group:A | 0.0484 | info | 74 | 271 of 5600 units with depth >= 20 split the samples into two clusters |
| null_excess | group:A | 2.02 | info | 96 | 10 null splits of 5 replicates; Breheny binomial test p < 0.05 in 10 (median p = 3.2e-49) |
| pc1_excess | group:B | 1.18 | info | 49 | first component carries 30.2% of the residual variance (1 = as after permuting) |
| n_pcs | group:B | 1 | info | 36 | components above the 95% quantile of 20 permutations |
| cov_excess_r2:sex | group:B | -0.0143 | info |  | median R^2 0.153 against 0.167 with permuted labels |
| cov_excess_r2:mouse | group:B | – | grey |  | every sample has its own level |
| loo_top | group:B | 0.577 | info | 56 | mean share of the most extreme sample in the top decile of rho (1 / n = 0.20) |
| outlier_share | group:B | 0.521 | info | 33 | units where one sample carries more than 50% of the squared residuals |
| bimodal_share | group:B | 0.0545 | info | 76 | 168 of 3084 units with depth >= 20 split the samples into two clusters |
| null_excess | group:B | 2.16 | info | 97 | 10 null splits of 5 replicates; Breheny binomial test p < 0.05 in 10 (median p = 8.2e-44) |
| n_outlier_samples | dataset | 0 | green |  | residual variance above Q3 + 1.5 IQR = 3.09: none |
| outlier_depth_corr | dataset | -0.782 | info | 18 | Spearman correlation of the residual variance with the library size |
| tie_genes | dataset | 0.298 | info | 98 | genes with two isoforms tied (>= 2) in >= 3 samples; 1.75% expected from pairs of different genes |
| tie_excess | dataset | 17 | amber |  | 29.8% of genes tied, 17.0 x the chance rate (1.75%); amber from 5.3% of genes tied |
| fractional_share | dataset | 0 | info |  | non-zero counts that are not integers |
| ism_share | dataset | – | grey |  | needs the column structural_category in meta.tsv.gz |
| mono_share | dataset | – | grey |  | needs the column exons in meta.tsv.gz |
| sigma_max | contrast | 0.979 | info | 8 | largest sigma* of the empirical null; 2 depth strata of 4326 genes |
| pi0_min | contrast | 0.961 | info | 82 | smallest Storey null fraction; 2 depth strata of 4326 genes |
| dense_signal | contrast | 0 | green |  | 1 when a stratum has sigma* > 1.5 and pi0 < 0.7: an empirical null would hide real changes |
