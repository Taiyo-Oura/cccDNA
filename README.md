# HBV cccDNA dynamics

Code, experimental data, saved posterior draws and figures for **Quantification of hepatitis B virus replication dynamics in a tetracycline-off inducible cell model**.

**Version 1.0.0 — 9 December 2026** · [GitHub release](https://github.com/Taiyo-Oura/cccDNA/releases/tag/v1.0.0) · [Zenodo archive, all versions](https://doi.org/10.5281/zenodo.24816224)

```text
codes/     Figure-specific R scripts, model, estimation and verification
data/      Replicate workbooks, treatment schedules, shared observations and starts
results/   Adopted posterior and the numerical inputs needed for reproduction
figure/    Figs. 1–3, S1–S5 and separate panels in PDF, SVG and PNG
```

## Quick start

Run from this folder with R (verified with R 4.5.1):

```sh
Rscript codes/Run_analysis.R setup
Rscript codes/Run_analysis.R check
Rscript codes/Run_analysis.R figures
```

New outputs go to `results/reproduced/`. The distributed data, posterior and figures are retained. All figures are drawn directly in R; no Python or layout assets are required. An installed Arial font matches the supplied artwork. Combined Fig. 1/2 include panel letters; separate panels omit them.

To regenerate numerical reports from the saved posterior and verify the results:

```sh
Rscript codes/Run_analysis.R summaries
Rscript codes/Run_analysis.R figures --results results/reproduced/results
Rscript codes/Run_analysis.R verify
```

The check compares numerical tables and all 13 PNG exports. Numerical tolerance is relative 1e-11 / absolute 1e-12; identical PNGs require matching graphics versions and fonts. Vector PDF/SVG exports are also generated. The scripts read the numerical tables, never the distributed images.

## Code files

`codes/` has 15 files and no subfolders.

| File | Purpose |
| --- | --- |
| `Fig1and2_fitting_validation.R` | Figs. 1/2: schedules, schematic, fitting and validation; separate Fig1a/b/c and Fig2a/b |
| `Fig3_source_contributions.R` | Fig. 3: source-specific production fluxes and cccDNA contribution |
| `FigS1_experimental_data.R` | Fig. S1: measurements from triplicate wells |
| `FigS2_predictive_intervals.R` | Fig. S2: credible and posterior predictive intervals |
| `FigS3_parameter_pairs.R` | Fig. S3: log-parameter pairs colored by r percentile |
| `FigS4_ETV_simulation.R` | Fig. S4: continued ETV treatment for one year |
| `FigS5_parameter_distributions.R` | Fig. S5: seven kinetic-parameter marginal distributions |
| `Figure_functions.R` | Shared plotting utilities and reproducible plot-data export |
| `Model_equations.c` | Piecewise ODE propagation and derivatives |
| `Model_functions.R` | Data preparation, domains, model interface, optimization and MCMC |
| `Posterior_functions.R` | Parameter, trajectory, validation and manuscript summaries |
| `Run_analysis.R` | Setup, checks, numerical reports, figures and re-estimation |
| `Check_results.R` | Data, model, posterior, integrity and reproduction checks |
| `Range_sensitivity.R` | Optional one-sided λ/r domain sensitivity |
| `Prior_sensitivity.R` | Optional sensitivity to observation-variance priors |

For an individual figure:

```sh
Rscript codes/Fig1and2_fitting_validation.R
Rscript codes/Fig3_source_contributions.R
Rscript codes/FigS1_experimental_data.R
```

Per-figure options are `--results PATH` (default `results/main`), `--plot-data PATH` (default `results/figure_data`), `--output PATH` (default `results/reproduced/figure`) and `--font FAMILY` (default Arial). The workflow driver's `--results` instead points to the parent containing `main/`. `--output PATH` selects a separate working directory; archived input folders are protected.

## Data and observation identity

`data/raw/cccDNA (d0-d60).xlsx` and `data/raw/intracellular HBV DNA (d0-d60).xlsx` contain sheets `Condition 1` through `Condition 8`. Columns `day`, `exp-1`, `exp-2`, `exp-3` and `drug` give sampling days, replicate copies/well and treatment annotations. Blank measurements are omitted without imputation. These canonical workbooks already use the model's condition numbering; importing them does not reassign conditions.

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

Wells were harvested at each sampling time; observations are not repeated measurements of the same well. Measurements obtained under common treatment histories are displayed in multiple conditions:

- Days 2–24: Conditions 1/3/4/6/7/8 share measurements, and Conditions 2/5 share measurements.
- Day 30: Conditions 3/4 and, separately, 7/8 share both markers.
- Days 32, 34, 36 and 39: Conditions 3/7 and 4/8 share both markers.
- Day 42: Conditions 3/7 and 4/8 share intracellular HBV DNA measurements.

The explicit map is in `data/shared_observations.csv`; identity follows confirmed provenance, not an automatic search for equal numbers. `data/processed/replicates.csv` contains displayed replicates. `analysis_data.csv` contains arithmetic triplicate means, `observation_id`, `use_for_fit` and `use_for_validation`; `shared_observation_audit.csv` lists repeated displays. Each distinct observation enters fitting or validation once. An observation used for fitting cannot also enter validation.

There are **260 displayed means**, **86 distinct fitting means** (43 per marker), and **68 distinct validation means** (35 cccDNA, 33 intracellular HBV DNA). `check` rebuilds the processed tables, verifies shared replicates and compares workbook treatment annotations with `data/treatment_schedules.csv`.

`data/estimation_starting_states.rds` holds computational starting points, not experimental observations or priors.

## Model and domains

C(t) and D(t) denote cccDNA and intracellular HBV DNA in copies/well:

```text
dC/dt = f rho D - d C
dD/dt = e(t) [s(t) + alpha C] - rho D
s(t)  = lambda [1 - exp(-r t)] before Tet, and 0 after Tet
e(t)  = 1 before ETV, and 1 - epsilon after ETV
```

States remain continuous at each switch. ETV multiplies both production terms; Tet removes the integrated-DNA term. Days 30 and 45 are fixed experimental conditions. The C implementation uses piecewise matrix exponentials; an independent R/deSolve solution checks its accuracy. `expm1` avoids cancellation when r t is small.

Optimization and MCMC use the same fixed bounds, defined from prespecified reference values rather than recentered on fitted estimates.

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

The baseline domains are 10⁻³–10³ times the reference values, with physical caps of 1 for f and ε and an assumed low initial DNA level of D(0) ≤100 copies/well. This D(0) cap is a modeling assumption, not a measured detection limit. The main domain lowers λ's baseline lower bound and raises r's baseline upper bound by four decades; their opposite bounds and all other domains remain fixed.

## Statistical model and MCMC

Least-squares fitting minimizes natural-log RSS over the 86 distinct fitting means. For posterior sampling, marker m has the model

```text
log(observed arithmetic replicate mean) ~ Normal(log(model prediction), v_m)
v_m ~ inverse-Gamma(shape=2, scale=0.5), independently for each marker.
```

This is the log of the arithmetic replicate mean, not the mean of replicate logs. The nine parameters/initial values have independent log-uniform priors within the stated domains. For variance v, the inverse-gamma density is proportional to v⁻³ exp(−0.5/v). Observation variances are unknown and are inferred separately for cccDNA and intracellular HBV DNA.

The adaptive Metropolis sampler integrates out the two variances analytically while sampling model parameters. It then generates each variance conditionally on the corresponding retained parameter draw: IG(2+n_m/2, 0.5+RSS_m/2). The resulting parameter/variance draws have the joint posterior distribution. Columns `sigma_ccc` and `sigma_dna` store standard deviations, so their squares are the variance draws.

Proposal coordinates are log parameters, with log(λr), log(r) and log(1−ε) used to improve sampling. The epsilon-coordinate Jacobian is included. Ten percent of proposals update log(r) uniformly over its feasible interval at fixed λr; the remaining proposals mix single-coordinate and multivariate random walks. Covariance adaptation stops at the end of warmup.

The main analysis uses four chains of **1,280,000 iterations**, discarding the first half of each: **2,560,000 retained joint draws**. Chain seeds are 2026121001–2026121004. Rank-normalized folded/split R-hat and coda spectral effective sample sizes are reported in `mcmc_diagnostics.csv`; screening criteria are R-hat <1.01 and ESS >400. Passing these checks is not evidence of model adequacy or identifiability.

## Summaries, figures and intervals

- **Table 1 and parameter-based statements:** posterior medians and equal-tailed 95% credible intervals from all retained draws. Half-lives are the medians of ln(2)/d and ln(2)/ρ computed for each draw.
- **Figs. 1/2/3/S2/S4 center lines:** pointwise posterior means on the original scale, after propagating each joint draw through the model. Marginal median or mean parameters are not substituted together to draw a single trajectory.
- **Trajectory bands:** pointwise 2.5th and 97.5th percentiles; no observation noise is added.
- **Fig. S2 posterior predictive bands:** normal observation error is added on the natural-log scale using the marker-specific standard deviation from the same joint draw. These include uncertainty in the observation variances and target a new summary-level replicate-mean measurement, not an individual well.
- **Fig. 3 contribution bars:** posterior mean ±1 posterior SD. Its production-flux bands are 95% credible intervals, as in the other trajectory figures.

Figs. 1/2/3/S2 use the same 20,000 chain-balanced joint draws, with seed 20260930+32. Day-zero credible summaries use all retained initial-value draws. Fig. S4 uses 20,000 joint draws with seed 20260930+91. The displayed curves and numerical tables use these deterministic subsets; full-posterior parameter summaries use all 2,560,000 draws.

Fig. 2b uses the same pointwise posterior mean predictions as Fig. 2a at observation times. Pearson correlation, Lin concordance and RMSE are calculated on the log10 scale using the 68 distinct validation observations. RSS values in the validation table describe these mean predictions; the minimized fitting RSS is stored separately as `fit$rss` in `analysis.rds`.

Under untreated Condition 1, Fig. 3 uses

```text
integrated source = lambda [1 - exp(-r t)]
cccDNA source     = alpha C(t)
cccDNA fraction   = alpha C(t) / {alpha C(t) + lambda [1 - exp(-r t)]}.
```

Each draw uses its own alpha, constant through time within that draw. The fraction concerns instantaneous production, not the nuclear recycling probability f. The mean fraction is the mean of the draw-specific fractions, not the ratio of mean fluxes.

Fig. S4 preserves untreated dynamics before ETV initiation on day 30. One year of treatment ends at model day 395. It assumes unchanged model parameters and culture conditions and has not been validated beyond the observation period.

Fig. S3 shows 3,000 reproducibly sampled joint draws colored by the posterior percentile of r. Numerical correlations use all retained draws after log10 transformation. Fig. S5 shows seven kinetic parameters; densities and quantiles use all retained draws, including the 0.89% of λ and r draws outside their displayed ranges. Distribution reference lines are medians.

## Re-estimation and optional sensitivity analyses

Reproducing figures does not require new MCMC. To repeat estimation:

```sh
Rscript codes/Run_analysis.R fit
Rscript codes/Run_analysis.R mcmc --results results/reproduced/results --workers 4
# Or run fitting, MCMC, reports and figures in sequence:
Rscript codes/Run_analysis.R all
```

The eight-start optimizer and MCMC use fixed seeds and computational starts. A new fit takes precedence when supplied through `--results`; otherwise the saved fit is used. Exact Monte Carlo reproduction requires the saved fit, starting points and compatible R/compiler environment. Optimization/platform differences can change regenerated draws; the archived posterior is the numerical reference. `--iterations 2000` is a software smoke test only. On Windows, execution is serial where fork-based parallelism is unavailable.

```sh
# Draw the domain-sensitivity figure from the compact archived table:
Rscript codes/Range_sensitivity.R figures
# Repeat the 6-by-6 domain-refit grid and diagonal MCMC comparisons:
Rscript codes/Range_sensitivity.R all
# Repeat the observation-variance prior sensitivity:
Rscript codes/Prior_sensitivity.R all
```

Domain sensitivity changes λ's lower bound and r's upper bound independently in one-decade steps 0–5. Its posterior comparisons use IG(2,0.5), 320,000 iterations per chain for alternative domains, and the saved 1,280,000-iteration main analysis at step 4. The compact `range_sensitivity.csv` stores the grid and posterior summaries. Optional response figures and auxiliary chain files are generated separately and are not bundled with the main/SI artwork.

Prior sensitivity compares IG(2,0.5) with IG(2,0.05), IG(2,5) and IG(1,0.5), holding data, parameter domains and model equations fixed. The baseline posterior is reused. Alternative chains use the seeds and iteration counts embedded in `Prior_sensitivity.R`. It reports parameter summaries, convergence diagnostics and the Fig. 3 day-50 fraction from all retained joint draws. It does not overwrite the adopted analysis.

## Files and requirements

`results/main/` contains the adopted `analysis.rds` and ten CSV tables: Table 1, MCMC diagnostics, credible trajectories, predictive intervals, observations/predictions, validation metrics, source contributions, one-year ETV trajectories, log-parameter correlations and manuscript summary values. The object includes the RSS fit, processed data, four posterior chains and analysis settings. Bounds and fitted parameter coordinates are natural logarithms; chain parameters and standard deviations are on their original scales.

`results/figure_data/` contains the pair-plot subset, r color scale, marginal distribution inputs and compact domain-sensitivity table. `results/verification/` contains integrity hashes, runtime versions and the verification report. Raw and processed data are both supplied so the observation accounting can be checked independently. Word manuscripts, reviewer correspondence and historical exploratory outputs are not included.

R packages: deSolve, readxl, coda, HDInterval, ragg and digest. Model checks/estimation need a C compiler for `R CMD SHLIB`. Drawing saved tables does not require compilation. PDF/SVG export uses Cairo-enabled R; Arial is needed for identical typography. Runtime versions are recorded in `results/verification/runtime_environment.txt`; fonts and third-party runtimes are not redistributed.

## 日本語の実行案内

`codes/`はサブフォルダなしで、各図のRコードと共通処理を収録しています。最初に`setup`、次に`check`、図を作る場合は`figures`を実行してください。採用した事後サンプルを収録しているため、図を見るための再推定は不要です。`summaries`は数値表の再計算、`verify`は収録結果との照合です。出力先は`results/reproduced/`で、収録済み結果は上書きしません。

パラメータと半減期は中央値、動態の線は事後平均、Fig. 3の寄与率は平均±SDです。観測分散は2マーカー別の未知量として推定し、事後予測には同時事後分布の分散を使います。任意の範囲・事前分布感度分析は別の出力先に保存されます。

## Citation and licence

The author order is recorded in `CITATION.cff`. Please cite the version used for your analysis. This is the official v1.0.0 release of the final manuscript analysis. Earlier development snapshots are not the official numerical reference. The MIT licence is retained in `LICENSE`.
