# Verification — v1.0.1 — 2026-12-04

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

The package retains 96 files, with 13 flat code files and 31 result files. Auxiliary range/profile analyses and reviewer-only outputs remain outside the publication package. `runtime_environment.txt` records the verified R 4.5.1 environment. `SHA256SUMS.txt` covers every release file except itself. GitHub–Zenodo release metadata is provided by `CITATION.cff`.

Zenodo archive: https://doi.org/10.5281/zenodo.24817783 (v1.0.1). The current main branch adds the assigned DOI to citation metadata after archiving; scientific files are identical to the tag.
