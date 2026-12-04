# Verification — v1.0.3 — 2026-12-05

## Original trajectory-mean convention restored

Figs. 1/2/S2 use pointwise arithmetic means of the joint posterior model trajectories on the original copies/well scale. The logarithm is applied for display. These are not trajectories evaluated at mean parameters. Fig. 2b uses the same means at the observation times. The 2.5th/97.5th percentiles defining credible and posterior predictive intervals are unchanged. At day 0, initial-value means and interval bounds use all retained draws.

Only three numerical tables change: `trajectory_credible_95.csv` gains a `mean` column, while retaining every existing value; `observed_vs_predicted.csv` and `fit_validation_metrics.csv` use the means. The experimental data, observation-use flags, model equations, fixed bounds, optimized fit, all 2,560,000 retained posterior draws, other numerical summaries and all 17 plotting-input tables are unchanged. No refitting or posterior resampling is needed for this change.

## Validation

Pearson correlation, Lin concordance and RMSE are calculated on the log10 scale. The 68 distinct validation observations comprise 35 cccDNA and 33 intracellular HBV DNA means. Posterior predictive coverage remains 33/35 and 33/33, respectively.

| Marker | n | Pearson R | Lin CCC | RMSE (log10) |
| --- | ---: | ---: | ---: | ---: |
| ccc | 35 | 0.983435 | 0.961549 | 0.308135 |
| dna | 33 | 0.991866 | 0.988243 | 0.183753 |

The residual sums in `fit_validation_metrics.csv` describe the plotted mean trajectories, not the minimized optimization RSS (65.7883356482992).

## Reproduction checks

The `check` command verifies archive hashes, C/R model equivalence, treatment switches, the complete-ETV limit, grid invariance, bounds, canonical data accounting, adopted RSS, and identical Fig. 2a/2b predictions. The `verify` command compares the 10 main numerical CSVs, 17 plotting-input CSVs, and 13 PNGs (40 checks).

Only Fig. 1, Fig. 2, Fig. S2 and their affected separate panels change. All other PNGs and SVGs reproduce identically; unrelated PDFs are preserved byte-for-byte. The optional lambda/r profile-likelihood diagnostic from v1.0.2 is unchanged.

## Mean versus median comparison

For the 0.5-day plotting grid from day 2 through day 60 across all eight conditions, mean-to-median differences have a median of 2.57% for cccDNA and 3.88% for intracellular HBV DNA. The maximum differences are 10.46% (0.0432 log10 units) and 19.82% (0.0785 log10 units), respectively. At day 0, the intracellular HBV DNA mean is 8.894 copies/well and the median is 0.319 copies/well; both use all retained draws. This larger relative difference reflects the skewed initial-value posterior. Mean and median columns are both available in the trajectory CSV, allowing direct reproduction of this comparison.

Zenodo archive: https://doi.org/10.5281/zenodo.24850048 (v1.0.3). The main branch adds the assigned DOI after archiving; scientific files are identical to the tagged release.
