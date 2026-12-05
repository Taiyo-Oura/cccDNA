# Verification — v1.0.5 — 2026-12-05

## Adopted parameter domains

Only lambda’s lower bound and r’s upper bound changed: lambda [1.115e7, 1.115e17] copies/well/day and r [1.4e-10, 1.4] day⁻¹. These correspond to four additional one-sided decades from baseline. All other bounds, canonical data, observation-use flags, treatment schedules and model equations are unchanged. D(0) remains [0.001,100]; f and epsilon remain bounded above by one.

## Posterior and numerical verification

Four 320,000-iteration chains discard the first half, retaining 640,000 joint draws. Exact reproduction of every archived draw was checked with the public MCMC entry point. The maximum rank-normalized folded/split R-hat is 1.003470 and minimum coda ESS is 1840.6.

The independent multistart refit recovered RSS 65.7883356483. The optional likelihood profiles cross the approximate 95% threshold on both sides for lambda and r, conditional on the fixed domains; all selected profile points have convergence code zero. This does not prove structural identifiability.

## Figure summaries

Figs.1/2/S2 use pointwise arithmetic means of joint-draw model trajectories on the original scale. Fig.2b uses these same predictions. Credible intervals contain parameter uncertainty; predictive intervals additionally use the jointly inferred marker-specific observation variance. Fig.3 retains posterior-mean flux curves with 95% credible bands and posterior-mean fraction bars with ±1 posterior SD.

| Marker | n | Pearson R | Lin CCC | RMSE log10 | Predictive coverage |
| --- | ---: | ---: | ---: | ---: | ---: |
| ccc | 35 | 0.983543 | 0.961242 | 0.309766 | 33/35 |
| dna | 33 | 0.992172 | 0.988306 | 0.183454 | 33/33 |

The same-data half-lives calculated as ln(2) divided by the posterior mean degradation rate are 5.46, 5.11 and 5.09 days for baseline, three additional decades and the adopted four additional decades.

The archived check command verifies 98 hashes, model/data consistency, all parameter bounds, unique observations, RSS and matching Fig.2 predictions. The reproduction verify command compares 40 main/SI tables and PNGs. The optional range-sensitivity table is generated separately by Range_sensitivity.R all and is not a result of the main-posterior summaries command.

GitHub release v1.0.5 is archived at https://doi.org/10.5281/zenodo.24850690 (concept DOI: https://doi.org/10.5281/zenodo.24816224). The main branch records the assigned version DOI; the release archive retains the concept DOI available when it was created.

## Original reporting convention

Table 1 uses posterior means. Reported half-lives are ln(2)/mean(rate), matching the original manuscript definition, rather than mean(ln(2)/rate). The posterior file and all interval limits are unchanged from v1.0.4. Numerical reports, curves and captions were regenerated with this convention.
