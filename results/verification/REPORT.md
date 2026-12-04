# Verification — v1.0.2 — 2026-12-04

## Optional likelihood diagnostic added in v1.0.2

`Rscript codes/Run_analysis.R profile` recalculates the lambda/r profile-likelihood check used in the response to the reviewer. The adopted fit, joint posterior, all experimental data, existing numerical tables and all figure files are byte-identical to v1.0.1.

The complete run evaluated 50 r points and 47 lambda points. All selected nuisance-parameter optimizations returned convergence code 0. Recalculated deviances agree with the earlier diagnostic within 1e-6; an independent calculation from the exported marker-specific RSS values agrees within 1e-9. At one lambda point, a converged candidate with numerically equivalent deviance was selected instead of a nonconverged candidate; the minimum-start convergence code remains in the CSV audit.

The approximate 95% likelihood-ratio cutoff is 3.8414588. Endpoint differences were 14.68834/29.69061 for r and 97.21881/12.53613 for lambda (lower/upper bounds), with threshold crossings on both sides of each numerical optimum. These are finite-grid checks conditional on the stated bounds, not proof of structural identifiability. Generated diagnostic tables are not bundled; the four CSVs are recreated by the command above. The standard archive/model/data checks were rerun after the addition.

## Main analysis retained from v1.0.1

Fig. 2b now uses the same pointwise posterior median trajectories as Fig. 2a. The medians are matched to each observation by condition, marker and sampling time. They are not predictions evaluated at a vector of median parameters.

Pearson correlation, Lin concordance and RMSE are calculated on the log10 scale. Only the 68 distinct validation observations are included: 33 intracellular HBV DNA and 35 cccDNA measurements. Shared observations and fitting observations are excluded as before. Predictive-interval coverage is unchanged (33/33 HBV DNA, 33/35 cccDNA).

| Marker | n | Pearson R | Lin CCC | RMSE (log10) |
| --- | ---: | ---: | ---: | ---: |
| Intracellular HBV DNA | 33 | 0.991096 | 0.987667 | 0.188583 |
| cccDNA | 35 | 0.983176 | 0.960197 | 0.314407 |

## Scope and verification

- The two changed numerical tables are `observed_vs_predicted.csv` and `fit_validation_metrics.csv`. Every one of the 260 displayed predictions matches the corresponding median in `trajectory_credible_95.csv`.
- An independent calculation reproduced the validation Pearson correlations, Lin concordances and RMSE values to absolute tolerance 1e-12.
- The raw/processed experimental data, observation-use flags, optimized parameters and full posterior are unchanged. No optimization or MCMC rerun was required.
- All other main-table values and all 17 plotting-input files are unchanged.
- Only Fig. 2 and its separate panel b change. The other 11 PNGs, including Fig. 2a and every supplementary figure, reproduce identically.
- `check` verifies archive integrity, C/R model equivalence, treatment switches, the complete-ETV limit, mesh/tolerance invariance, bounds, data accounting, the adopted RSS, and the Fig. 2a/2b prediction identity.
- `verify` compares all 10 main CSVs, 17 plotting-input CSVs and 13 PNGs (40 checks). Table tolerances are relative 1e-11 / absolute 1e-12.

The residual sums in `fit_validation_metrics.csv` now describe posterior median predictions, not the minimized RSS. The minimized natural-log RSS remains 65.7883356482992 in the saved fit.

The complete adopted posterior is preserved byte for byte. SHA-256 of `results/main/analysis.rds`:

```
d6cba1940dce446306eb2ef322739de1f0871639cb7146f7654a3f4c21cbfefc
```

The package retains 97 files, with 14 flat code files and 31 result files. The optional profile diagnostic code is included; its generated outputs and alternative-domain analyses are not bundled. `runtime_environment.txt` records the verified R 4.5.1 environment. `SHA256SUMS.txt` covers every release file except itself. GitHub–Zenodo release metadata is provided by `CITATION.cff`.

Zenodo archive: https://doi.org/10.5281/zenodo.24819003 (v1.0.2). The current main branch adds the assigned DOI after archiving; scientific files and the profile code are identical to the tag.
