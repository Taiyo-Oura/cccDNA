# Verification — 2026-12-04

The publication package contains 96 files. Its four top-level folders are `codes/`, `data/`, `results/` and `figure/`. The 13 code files are flat; each participates in the documented workflow.

`results/` contains 31 files: 11 main-analysis files, 17 inputs for Figs. S3/S5 and three reproducibility records. Alternative-domain MCMC, range comparisons, profile diagnostics, r-quartile reports, five-year threshold calculations, unused source-AUC summaries and response-only tables are excluded. These analyses remain in the original working project. The publication workflow does not regenerate them.

| Check | Result |
| --- | --- |
| Scientific inputs and artwork | All eight data files, the adopted main posterior and all 39 PDF/SVG/PNG files are byte-identical to the previous publication package |
| Model and data | C/R equivalence, treatment switches, complete-ETV limit, mesh/tolerance checks, parameter bounds and canonical-data checks passed |
| Observation accounting | 260 displayed means; 86 unique fitting and 68 unique validation means |
| Main numerical inputs | Nine retained/renamed CSV tables reproduced within relative 1e-11 / absolute 1e-12 tolerance; the ETV table retains only the scenario used in Fig. S4 |
| Manuscript values | Nine reported values consolidated in `main/manuscript_summary.csv`; half-lives, ETV contrasts and one-year prediction agree with the previous full-posterior/subset summaries |
| Plotting inputs | All 17 required Fig. S3/S5 inputs reproduce within tolerance |
| Main/SI figures and panels | All 13 PNGs regenerated identically from the retained/recomputed inputs |
| Optimization | Main-domain-only optimization exactly reproduced the adopted parameter vector, bounds and RSS (65.7883356482992) |
| MCMC workflow | Four 2,000-iteration test chains and sampler metadata exactly matched the previous workflow |

`Rscript codes/Run_analysis.R verify` checks 10 main CSVs, 17 plotting-input CSVs and 13 PNGs (40 checks). Short MCMC chains verify software equivalence only and do not pass the publication convergence screen. They are not distributed as analysis results. The complete adopted posterior is unchanged; no full MCMC rerun was needed for this cleanup.

The full posterior is preserved byte for byte, including historical metadata. Its source in the original working project is:

```
revision/results/condition67_corrected_20261126/domain_1e9/run_1280000/global_r_proposal/analysis.rds
```

SHA-256 of `results/main/analysis.rds`:

```
d6cba1940dce446306eb2ef322739de1f0871639cb7146f7654a3f4c21cbfefc
```

`runtime_environment.txt` records the R environment. `SHA256SUMS.txt` covers all release files except itself. Run `Rscript codes/Run_analysis.R check` for integrity/model/data checks; the root README gives the full reproduction commands.

Temporary builds, test chains and duplicate generated outputs are excluded. The scientific-package checks above preceded publication. Citation metadata was subsequently added for the GitHub–Zenodo release; numerical inputs and figures remain unchanged. This cleanup changes the release contents and reporting workflow, not the adopted scientific analysis or figure design.

Zenodo archive: https://doi.org/10.5281/zenodo.24816225 (v1.0.0). The DOI was added to the main-branch README and citation metadata after archiving; the archived tag remains unchanged.
