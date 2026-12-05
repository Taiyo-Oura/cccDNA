# HBV cccDNA dynamics

Code, data and results for **Quantification of hepatitis B virus replication dynamics in a tetracycline-off inducible cell model**.

Archived analysis: **v1.0.5** · [Zenodo DOI: 10.5281/zenodo.24816224](https://doi.org/10.5281/zenodo.24816224) · [GitHub release](https://github.com/Taiyo-Oura/cccDNA/releases/tag/v1.0.5)

```text
codes/     15 code files; no subfolders
data/      Experimental data, treatment schedules and estimation starts
results/   Main posterior, manuscript/SI inputs and reproducibility records
figure/    Main figures, supplementary figures and separate panels
```

## Quick start

Run from this folder with R (verified with R 4.5.1):

```sh
Rscript codes/Run_analysis.R setup
Rscript codes/Run_analysis.R check
Rscript codes/Run_analysis.R figures
```

New outputs go to `results/reproduced/`. The archived scientific data, posterior draws and main/SI figures are retained. All figures are drawn directly in R, without Python or layout assets. An installed Arial font matches the distributed artwork. The R schematic follows the adopted design but is not a pixel-identical copy of the earlier artwork.

## Code files and figures

Each figure script reads its numerical inputs, draws the panels and exports PDF, SVG and PNG. Colors, axis ranges and layout are defined in the code.

| File in `codes/` | Purpose / output |
| --- | --- |
| `Fig1and2_fitting_validation.R` | Fig. 1/2: schedules, model schematic, fitting and validation; also exports Fig1a/b/c and Fig2a/b |
| `Fig3_source_contributions.R` | Fig. 3: source-specific HBV DNA production and cccDNA contribution |
| `FigS1_experimental_data.R` | Fig. S1: three replicate measurements per condition |
| `FigS2_predictive_intervals.R` | Fig. S2: credible and posterior predictive intervals |
| `FigS3_parameter_pairs.R` | Fig. S3: parameter pairs colored by r percentile |
| `FigS4_ETV_simulation.R` | Fig. S4: one-year ETV simulation |
| `FigS5_parameter_distributions.R` | Fig. S5: seven dynamic-parameter marginal distributions |
| `Run_analysis.R` | Setup and workflow: checks, figures, numerical reports, optimization and MCMC |
| `Model_functions.R` | Initial values, bounds, model interface, data preparation, optimization and posterior sampling |
| `Model_equations.c` | Piecewise ODE propagation and derivative implementation |
| `Posterior_functions.R` | Numerical reports, intervals, validation, source contributions and manuscript values |
| `Figure_functions.R` | Shared R drawing/export functions and posterior plot-data export |
| `Range_sensitivity.R` | Optional one-sided domain refits, MCMC comparisons and Response Fig. 1 |
| `Profile_likelihood.R` | Optional lambda/r likelihood profiles, with marker-specific variances profiled analytically |
| `Check_results.R` | Archive integrity, C/R equivalence, data checks and reproduction comparisons |

For one figure only:

```sh
Rscript codes/Fig1and2_fitting_validation.R
Rscript codes/Fig3_source_contributions.R
Rscript codes/FigS1_experimental_data.R
```

Combined Fig. 1/2 retain panel letters; separate panels omit them. PDF/SVG are vector exports, with SVG glyphs outlined by R's device. PNG exports are also supplied. The scripts read numerical tables, never the existing figures.

Per-figure options: `--results PATH` (default `results/main`), `--plot-data PATH` (default `results/figure_data`), `--output PATH` (default `results/reproduced/figure`), and `--font FAMILY` (default Arial). The workflow driver's `--results` instead points to the parent containing `main/`.

## Reproduce tables or re-estimate

```sh
# Recalculate reports from saved posterior draws, then compare tables/figures
Rscript codes/Run_analysis.R summaries
Rscript codes/Run_analysis.R figures --results results/reproduced/results
Rscript codes/Run_analysis.R verify

# Full re-estimation, numerical reports and figures
Rscript codes/Run_analysis.R all
```

`verify` compares 10 main-analysis CSV tables, 17 plotting-input CSVs and 13 PNGs with the archive. Numerical tolerance is relative 1e-11 / absolute 1e-12. PNG identity depends on matching R/graphics versions and fonts. `--output PATH` selects a separate working directory; archived inputs are protected. Full re-estimation is much more expensive than redrawing figures, and is unnecessary to inspect the saved results.

```sh
Rscript codes/Run_analysis.R fit
Rscript codes/Run_analysis.R mcmc --results results/reproduced/results --workers 4
Rscript codes/Run_analysis.R --help
```

Four chains use 320,000 iterations each for the selected one-sided domain (λ reference-value multipliers 10⁻⁷–10³; r multipliers 10⁻³–10⁷). Half of each chain is warmup. `--iterations 2000 --output results/reproduced/smoke` is a software test only; it must not replace the converged analysis. Seeds and computational starts are fixed. Platform differences can affect optimization and Monte Carlo trajectories; the archived draws are the exact numerical reference. Windows uses serial execution when fork-based parallelism is unavailable; verification was performed on macOS.

Dependencies are deSolve, readxl, coda, HDInterval, ragg and digest. PDF/SVG export needs Cairo-enabled R graphics. Model checks, estimation and numerical reports also need a C compiler for `R CMD SHLIB`; drawing saved tables does not. Versions are recorded in `results/verification/runtime_environment.txt`. Fonts and third-party runtimes are not redistributed.

## Useful outputs and inputs

`results/` contains 31 files in three folders. All support the adopted main analysis or manuscript/SI figures. Optional likelihood-profile outputs are generated on request and are not bundled with these archived results.

| Folder | Files | Contents |
| --- | ---: | --- |
| `main/` | 11 | Saved main posterior and 10 numerical tables, listed below |
| `figure_data/` | 17 | Paired draws, r color scale, seven-parameter marginal summary, and seven histogram/density pairs used by Figs. S3/S5 |
| `verification/` | 3 | Integrity hashes, R environment and verification/provenance report |

The 11 files in `results/main/` are:

| File | Used for |
| --- | --- |
| `analysis.rds` | Adopted joint posterior, RSS fit and analysis data; source for all posterior summaries |
| `Table1_parameter_summary.csv` | Table 1 and initial-value summaries for the figures |
| `mcmc_diagnostics.csv` | Convergence checks of the saved main posterior |
| `trajectory_credible_95.csv` | Figs. 1/2/S2: mean trajectories and credible intervals (medians also retained) |
| `trajectory_predictive_95.csv` | Fig. S2: posterior predictive intervals |
| `observed_vs_predicted.csv` | Figs. 1/2/S2: plotted observations, pointwise posterior mean predictions and observation-use flags |
| `fit_validation_metrics.csv` | Fig. 2: agreement with posterior mean trajectories and predictive-interval coverage |
| `Fig3_source_flux_and_fraction.csv` | Fig. 3: production fluxes and contribution summaries |
| `ETV_one_year_trajectory.csv` | Fig. S4: continued ETV treatment; only the displayed scenario |
| `parameter_correlations_log10.csv` | Full-posterior Pearson correlations cited in the main text with Fig. S3 |
| `manuscript_summary.csv` | Reported half-lives, treatment contrasts, day-50 contribution, one-year extrapolation and observation counts; each row identifies its calculation basis |

`figure_data/` is regenerated from the complete posterior by the `figures` stage. Fig. S3 displays 3,000 draws; Fig. S5 density estimates and numerical summaries use all retained draws. Other figures read directly from `main/` or `data/processed/`.

- `data/treatment_schedules.csv`: experimental treatment times, shared by the model and Fig. 1.
- `data/shared_observations.csv`: confirmed additional sharing map.
- `data/estimation_starting_states.rds`: computational starts for reproducible estimation, not experimental observations or priors.

## 日本語の実行案内

`codes`はサブフォルダなしの14ファイルです。図は各FigのRファイルから個別に作成できます。共通処理、設定、解析、検証は用途別に集約しています。

初回は `Rscript codes/Run_analysis.R setup`、全図の作成は `Rscript codes/Run_analysis.R figures` です。新しい出力先は `results/reproduced/` で、収録済みの結果は上書きしません。採用した事後サンプルは変更していません。`results`は本文・SIと再現性確認に必要な31ファイルだけです。補助解析・査読回答用の表は収録せず、λ/rのprofile likelihood確認は `Rscript codes/Run_analysis.R profile` で再計算できます。採用済みの推定値・事後分布は上書きしません。

## Experimental data

### Canonical inputs

`data/raw/cccDNA (d0-d60).xlsx` and `data/raw/intracellular HBV DNA (d0-d60).xlsx` contain sheets `Condition 1` through `Condition 8`. `day` is time in days; `exp-1`, `exp-2` and `exp-3` are replicate measurements in copies/well. The `drug` column records treatment annotations. Blank measurement cells are omitted; no missing value is imputed.

The sheets already use the model's condition numbering. The data preparation code reads them directly, without reassigning conditions. The authoritative cccDNA workbook resolves the earlier publicly distributed day 2–24 replicate discrepancy. Complete datasets formerly labelled Conditions 6 and 7 were reassigned to the matching schedules before creating these canonical files. The observation values themselves were not changed by this reassignment. Checks compare every sheet's drug annotations with `data/treatment_schedules.csv`.

| Condition | Role | ETV start | Tet start |
| --- | --- | --- | --- |
| 1 | Fitting | None | None |
| 2 | Fitting | Day 0 | None |
| 3 | Fitting | Day 30 | None |
| 4 | Fitting | None | Day 30 |
| 5 | Validation | Day 0 | Day 30 |
| 6 | Validation | Day 30 | Day 30 |
| 7 | Validation | Day 30 | Day 45 |
| 8 | Validation | Day 45 | Day 30 |

### Processed tables

`data/processed/replicates.csv` contains one row per displayed replicate. `data/processed/analysis_data.csv` contains arithmetic replicate means and the following columns:

| Column | Meaning |
| --- | --- |
| `condition` | Model condition, 1–8 |
| `marker` | `ccc`: cccDNA; `dna`: intracellular HBV DNA |
| `time` | Days since the experimental time origin |
| `value` | Arithmetic mean in copies/well |
| `source` | Provenance label |
| `shared_group` | Confirmed shared-measurement group |
| `observation_id` | Shared group + marker + time; identity of the experimental observation |
| `use_for_fit` | This row represents a unique observation in the fitting likelihood |
| `use_for_validation` | This row represents a unique held-out observation |
| `role` | Experimental condition's fitting/validation designation |

`role` labels the condition; it does not override the two observation-use flags. Repeated displays remain available for plotting. Only the selected representative enters a quantitative fit or validation metric.

### Shared measurements

Wells were harvested at each sampling time; the measurements are not repeated longitudinal sampling of the same well. Some measurements obtained under common treatment histories were displayed in multiple conditions:

- Days 2–24: Conditions 1/3/4/6/7/8 share untreated measurements; Conditions 2/5 share ETV-from-day-0 measurements.
- Day 30: Conditions 3/4 and, separately, 7/8 share both markers.
- Days 32, 34, 36 and 39: Conditions 3/7 and 4/8 share both markers.
- Day 42: the same pairs share intracellular HBV DNA measurements.

The explicit additional mapping is in `data/shared_observations.csv`. Grouping follows confirmed provenance, not an automatic search for equal numbers. All three replicate values in each shared group are checked. The lowest-numbered condition supplies its representative; an observation used for fitting cannot also count as validation.

The processed data contain 260 displayed means, 86 unique fitting means (43 per marker), and 68 unique validation means (35 cccDNA, 33 intracellular HBV DNA). `shared_observation_audit.csv` lists the repeated displays. All processed tables are regenerated by `codes/Model_functions.R`; `Rscript codes/Run_analysis.R check` verifies their agreement with the archived analysis.

## Model and statistical definitions

### Dynamics and schedules

Let C(t) be cccDNA and D(t) intracellular HBV DNA, both in copies/well:

```
dC/dt = f rho D - d C
dD/dt = e(t) [s(t) + alpha C] - rho D
s(t)  = lambda [1 - exp(-r t)] before Tet, and 0 after Tet
e(t)  = 1 before ETV, and 1 - epsilon after ETV
```

The states remain continuous at switches. ETV multiplies both HBV DNA production terms; Tet removes the integrated-DNA production term. Treatment days are fixed in `data/treatment_schedules.csv`. The C implementation propagates the piecewise linear model using matrix exponentials; an independent R/deSolve solution is used for verification. `expm1` avoids loss of precision when r t is small.

### Parameters and domains

Optimization and posterior inference use the same fixed bounds. Bounds are defined from prespecified reference values, not fitted estimates.

| Symbol | Code name | Unit | Reference value | Main domain |
| --- | --- | --- | ---: | --- |
| C(0) | `x0` | copies/well | 1.829e5 | 182.9 to 1.829e8 |
| D(0) | `y0` | copies/well | 1 | 0.001 to 100 |
| d | `dx` | day⁻¹ | 0.193 | 1.93e-4 to 193 |
| ε | `epsilon` | dimensionless | 0.999 | 9.99e-4 to 1 |
| λ | `lambda` | copies/well/day | 1.115e14 | 1.115e7 to 1.115e17 |
| f | `f` | dimensionless | 0.0877 | 8.77e-5 to 1 |
| α | `alpha` | day⁻¹ | 1 | 0.001 to 1000 |
| ρ | `rho` | day⁻¹ | 0.1 | 1e-4 to 100 |
| r | `rr` | day⁻¹ | 1.4e-7 | 1.4e-10 to 1.4 |

The domains for parameters other than λ and r start from 10⁻³–10³ times the reference values. Six-order-of-magnitude domains have precedent in quantitative biological modeling ([Raue et al., 2013](https://doi.org/10.1371/journal.pone.0074335)); this is a broad initial domain, not a general guarantee of sufficiency. D(0) is constrained to 0.001–100 copies/well to encode an assumed low intracellular HBV DNA level at Tet withdrawal. The cap is a modeling assumption, not a measured detection limit. The upper bounds of f and ε are 1 because they are proportions. The selected λ lower bound and r upper bound are each four additional orders beyond their baseline boundaries; the opposite bounds remain fixed.

The two observation standard deviations describe measurement variability; their variances have the priors described below.

### Estimation and posterior sampling

Point estimates minimize the sum of squared natural-log residuals over the 86 unique fitting means. `fit_multistart()` uses eight starts in the fixed main-analysis domain. The saved computational start and random seed recover the adopted minimum RSS to numerical precision in the verified environment. This numerical search does not prove a global optimum.

For marker m, the observation model is

```
log(observed arithmetic replicate mean) ~ Normal(log(model prediction), v_m).
```

Thus this is the log of the arithmetic mean, not the mean of replicate logs. Independent bounded log-uniform priors are used for the nine model parameters/initial values. Each observation variance v_m has an independent inverse-gamma prior with shape 2 and scale 0.5: its density is proportional to v_m^(-3) exp(-0.5/v_m).

The Metropolis sampler integrates out the two variances analytically while updating the nine model parameters. It then draws each variance from its conditional inverse-gamma posterior for each retained parameter draw. Proposal coordinates include log(λr), log(r) and log(1−ε), with the required Jacobian. Ten percent of proposals sample log(r) uniformly over its feasible interval at fixed λr. Of the remaining proposals, 15% update a single coordinate and the rest use a multivariate Gaussian random walk. Covariance adaptation is restricted to warmup.

The main analysis has four chains of 320,000 iterations, discarding the first half: 640,000 joint draws remain. Parameter summaries, correlations and diagnostics use all retained draws. Rank-normalized folded/split R-hat and coda spectral ESS are reported; the screening criteria are R-hat < 1.01 and ESS > 400. These checks do not establish model adequacy or identifiability.

### Intervals and source contributions

Table 1 reports arithmetic posterior means, matching the original manuscript. Reported half-lives are calculated as ln(2) divided by the posterior mean rate (d or ρ), not as the posterior mean of draw-specific half-lives. Conditional half-lives use the mean d within each r-quartile group. Fig. 3 source curves and Fig. S4 use arithmetic means of draw-specific predictions; Fig. 3 fraction bars and the reported day-50 fraction use the mean of draw-specific fractions. For heavily skewed parameters such as λ, the posterior mean can lie outside the equal-tailed 95% credible interval. These mean parameter values are not substituted jointly into the ODE to draw the curves. The median reference lines in the marginal-distribution diagnostic (Fig. S5) remain explicitly labeled as medians.

Main trajectories use 2,000 joint posterior draws (seed = base seed + 32). Their pointwise 2.5th/50th/97.5th percentiles define the median and 95% credible interval. At time zero, the full retained initial-value samples determine the credible summaries. Posterior predictive intervals add normal error on the natural-log scale using the matching marker-specific variance draw. They describe a new replicate-mean observation, not an individual replicate or a simultaneous trajectory band.

For Figs. 1/2/S2, each joint posterior sample is first propagated through the model. The center line is the arithmetic mean of those trajectories at each time point, on the original copies/well scale; the logarithm is applied only for display. It is not the trajectory obtained from mean parameter values. Interval bounds remain the 2.5th and 97.5th percentiles. At day 0, the mean and interval bounds use all retained initial-value draws.

Fig. 2b compares the observations with the same pointwise posterior mean trajectories as Fig. 2a, evaluated at the observation times. Pearson correlation, Lin concordance and RMSE are computed after log10 transformation, using only the 68 distinct validation observations. The residual sums in `fit_validation_metrics.csv` also refer to these mean trajectories; they are not the minimized optimization RSS stored in `analysis.rds`. Posterior predictive coverage uses the existing predictive intervals.

Under untreated Condition 1, the instantaneous production fluxes are

```
integrated source = lambda [1 - exp(-r t)]
cccDNA source     = alpha C(t)
cccDNA fraction   = alpha C(t) / {alpha C(t) + lambda [1 - exp(-r t)]}.
```

Every draw uses its own α and corresponding C(t); α is constant over time within that draw. Fig. 3 uses the same 2,000 joint draws as the main trajectory figures. Flux curves show posterior means and 95% credible intervals, without observation noise. Fraction bars show the posterior mean ±1 posterior SD. The fraction is a production-source contribution, not a nuclear recycling probability.

One-year treatment extrapolations use 1,000 joint draws (base seed + 91). One year after day-30 initiation is model day 395. Extrapolation assumes the fitted model and culture conditions continue to hold; it is not an independently validated long-term experimental result.

### Posterior dependence

The numerical correlation table uses Pearson correlations after log₁₀ transformation, calculated from all retained draws. Fig. S3 displays 3,000 sampled joint draws (seed 20261027), colored by r's percentile in the complete posterior. Its plotting subset does not define the numerical summaries. Overlap and weak linear correlation do not demonstrate statistical independence.

### Optional likelihood-profile check

```sh
Rscript codes/Run_analysis.R profile
# Optional separate destination
Rscript codes/Run_analysis.R profile --output results/reproduced/profile_check
```

`codes/Profile_likelihood.R` profiles λ and r under the main analysis's normal observation model on the natural-log scale of the 86 distinct replicate means. The two marker-specific variances are maximized analytically at RSS_m/n_m; the objective, up to an additive constant, is sum_m n_m log(RSS_m/n_m). This is a likelihood diagnostic without priors, not the posterior density or the unweighted RSS objective used for the adopted point fit.

For each fixed λ or r, the other eight model parameters/initial conditions are reoptimized within the unchanged main-analysis bounds. Eight starts locate the likelihood optimum; each profile point uses multiple starts, including a continuation start and a compensatory λr start. Historical RSS-profile solutions embedded in the saved object supply optional starting values only. Every reported likelihood is recalculated. The complete parameter domain is covered by a grid with additional points near the optimum. The fixed seed is 20261125.

Four CSV files are written to `<output>/profile_likelihood/`: `likelihood_fit_starts.csv`, `profile_likelihood_rr.csv`, `profile_likelihood_lambda.csv` and `summary.csv`. The point tables contain nuisance estimates, marker-specific RSS values, likelihood-ratio differences and convergence codes. If a converged solution is within 1e-7 deviance units of the numerical minimum across starts, it is selected; `minimum_start_convergence` preserves the status of the absolute-minimum start.

The diagnostic reports whether the profile crosses the approximate 95% chi-square cutoff (one degree of freedom; 3.84146) on either side of the numerical optimum. This is a finite-grid, numerical check conditional on the fixed bounds; it does not prove structural identifiability or domain-independent precision. Inspect optimizer status before interpreting a run. The diagnostic never overwrites the adopted RSS fit, posterior, numerical summaries or figures. It is optional and is not part of `all`.

### Optional search-domain sensitivity

```sh
# Recreate Response Fig. 1 from the compact archived numerical table
Rscript codes/Range_sensitivity.R figures
# Repeat the complete 6-by-6 refit grid and four-chain posterior comparisons
Rscript codes/Range_sensitivity.R all
```

Only the λ lower bound and r upper bound are relaxed, in one-decade steps 0 through 5. Opposite bounds, other parameter domains, the 86 unique fitting observations and the inference method remain fixed. The minimum natural-log RSS decreases from 77.3003 to 65.7883 and reaches a plateau at step 3. Posterior inspection motivates step 4: at step 3, r's 97.5th percentile (0.1372) remains close to its upper bound (0.14). The same-data cccDNA half-lives, calculated as ln(2) divided by the posterior mean degradation rate, are 5.46, 5.11 and 5.09 days at steps 0, 3 and 4. These are aligned domain comparisons, not a comparison with the historical manuscript estimate.

`results/figure_data/range_sensitivity.csv` contains the RSS grid and posterior summaries. The optional script writes refits, chain draws, diagnostics and PDF/SVG/PNG response figures to a separate output folder. Cached refits and posterior files are reused. Panel b displays posterior means and 95% credible intervals at steps 0, 3 and 4; the retained step-5 calculations remain available as supporting sensitivity checks. Other parameters and source-contribution estimates are not assumed invariant. Main/SI figure files remain under `figure/`; response artwork is generated on demand.

### Result objects and reproducibility

`results/main/analysis.rds` contains the adopted `fit`, `data` and `mcmc` objects. `mcmc$chains` contains four matrices on the natural parameter scale, with nine model columns and `sigma_ccc`, `sigma_dna`. `fit$par` and parameter bounds are on the natural-log scale. `fit$rss` is the natural-log RSS. Initial states for exact computational reproduction are stored separately in `data/estimation_starting_states.rds`.

The archived posterior was regenerated in the selected domain. Each chain uses seed 2026120900 + chain number, making the saved 640,000 retained draws exactly reproducible with the archived RSS fit and starting states. Separate auxiliary-analysis posterior files are omitted; one compact range-sensitivity summary table is retained for figure reproduction. A new `fit` run writes `results/reproduced/results/main/fit.rds`; `mcmc` uses this new fit when supplied through `--results`, or the fit inside the saved `analysis.rds` otherwise. `all` runs only the main analysis. The optional `profile` stage is separate; `all` does not generate profile diagnostics, alternative-domain MCMC or five-year threshold analyses.

## Source and release

Original project: [Taiyo-Oura/cccDNA](https://github.com/Taiyo-Oura/cccDNA). The MIT licence is retained in `LICENSE`. Software release `v1.0.5` restores posterior-mean reporting in Table 1, source curves and associated text, and computes reported half-lives from the mean rates as in the original manuscript. The selected one-sided four-decade domains, optimized fit, posterior draws, experimental data, ODE, treatment schedules and interval limits are unchanged from v1.0.4. Figs. 1/2/S2 retain their posterior-mean trajectories and matching Fig. 2b predictions. Use the tagged release or its Zenodo archive to retrieve that exact version. `CITATION.cff` records the confirmed author order and citation metadata. The current main branch records the DOI assigned after the tagged release was archived.

Verification records are in `results/verification/`; `SHA256SUMS.txt` checks archive integrity. Historical strings inside saved result objects are provenance metadata and are not executable path dependencies.
