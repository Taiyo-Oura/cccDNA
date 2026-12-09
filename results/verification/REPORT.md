# Verification of official v1.0.0 — 9 December 2026

This release is the numerical reference for the final manuscript analysis. The adopted experimental data, posterior samples, numerical tables and main/SI figure exports were preserved. The manuscript summary table was regenerated from the same adopted posterior.

## Inference and data

- Separate unknown observation variances for cccDNA and intracellular HBV DNA, each with inverse-gamma(shape 2, scale 0.5) prior. Model parameters and initial values have independent bounded log-uniform priors.
- Four chains of 1,280,000 iterations; the first half of each discarded. The archive contains 2,560,000 joint parameter/observation-SD draws.
- All 11 sampled quantities pass R-hat <1.01 and ESS >400: maximum rank-normalized folded/split R-hat 1.000652; minimum coda spectral ESS 7,260.
- 86 distinct fitting means and 68 distinct validation means. Shared observations are counted once. Workbook drug annotations agree with the model schedules.
- Minimum natural-log RSS: 65.7883356483. Only the lower lambda bound and upper r bound differ from their baseline domains, by four decades.

## Reproduction performed for this release

1. Re-ran all four full-length MCMC chains through the publication entry point with the saved least-squares fit and documented starts/seeds. Every retained parameter and observation-SD draw was identical to the adopted archive (R `identical` for the complete chain list).
2. Regenerated numerical summaries from the archived posterior and recreated Figs. 1–3, S1–S5 and separate panels with the publication scripts.
3. Passed 40 reproduction checks: 27 numerical CSV tables within relative tolerance 1e-11 / absolute tolerance 1e-12, and all 13 PNG exports byte-for-byte. PDF and SVG exports were also generated.
4. Passed C/R ODE equivalence, treatment switching, complete ETV suppression, output-mesh/tolerance invariance, parameter-bound, data-identity, posterior-structure and RSS checks.
5. Confirmed that Fig. 2a and Fig. 2b use the same posterior mean predictions.
6. Recreated the optional domain-sensitivity response figure from the archived compact sensitivity table. Optional sensitivity scripts are supplied separately from the main/SI artwork; full auxiliary chains are not bundled.

These checks establish reproducibility of this implementation and its adopted outputs, not model adequacy or structural identifiability. Exact PNG and Monte Carlo reproduction can depend on the recorded runtime and fonts.

## Reporting conventions

Parameters and draw-specific half-lives: posterior medians and equal-tailed 95% credible intervals. Trajectory center lines: pointwise posterior means. Fig. 3 contribution bars: means ±1 posterior SD. Its production-flux bands: 95% credible intervals. Posterior predictive intervals use the marker-specific observation variance from the corresponding joint draw.

The archived Fig. 3 day-50 mean contribution is 27.6654% (posterior SD 21.5200 percentage points), based on the same deterministic 20,000-draw subset as the figure. Median cccDNA and intracellular HBV DNA half-lives are 5.61309 and 9.54947 days, respectively.

`SHA256SUMS.txt` covers every distributed file except itself. `Run_analysis.R check` verifies these hashes and the model/data/posterior checks. `verify` checks regenerated outputs. See README.md for commands and runtime requirements.
