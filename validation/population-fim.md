# Population practical identifiability: validation

Run on 2026-12-08 with `Rscript validation/population-fim.R 200` (pkident 0.1.0 development version, nlmixr2est 7.1.0, rxode2 5.1.8, R 4.5.3). Raw results: `population-fim-results.csv`; estimates: `population-fim-estimates.csv`.

## Checks

1. **Closed-form check.** For the one-compartment IV bolus model with BSV on CL and V and combined residual error, the information from `population_identifiability()` equals the FO block-diagonal information written out independently from the analytic solution (relative tolerance 1e-7), with residual variances estimated or known; the same holds for the BSV information under exponential error (`tests/testthat/test-population.R`).
2. **Repeated estimation.** One-compartment oral model (A3; ka = 1, CL = 2, V = 20, dose 100), samples at 0.25, 0.5, 1, 2, 4, 8, 12, 24 h, log-normal BSV with omega^2 = 0.09 on CL, V and ka, additive 0.05 plus 10% proportional error. For each scenario 200 data sets were simulated and fitted by FOCEi (nlmixr2) with all fixed effects, BSV variances and residual SDs estimated. Empirical RSE: SD of the log estimates (fixed effects) or SD of the estimates divided by the true value (variances). Monte Carlo uncertainty of an empirical RSE from 200 data sets is about 5%.

## Results

| Scenario | Parameter | Expected RSE % | Empirical RSE % | Ratio | Mean bias % |
| --- | --- | ---: | ---: | ---: | ---: |
| 50 individuals | CL | 4.30 | 4.41 | 1.02 | 0.5 |
| | V | 4.39 | 4.36 | 0.99 | 0.6 |
| | ka | 4.66 | 4.63 | 1.00 | 0.1 |
| | omega2(CL) | 20.57 | 18.59 | 0.90 | -5.2 |
| | omega2(V) | 21.30 | 19.25 | 0.90 | -2.9 |
| | omega2(ka) | 24.01 | 26.39 | 1.10 | -1.5 |
| | sigma2_prop(cp) | 14.11 | 11.54 | 0.82 | -0.3 |
| | sigma2_add(cp) (unresolved) | 138.65 | 52.14 | 0.38 | -4.3 |
| 20 individuals | CL | 6.80 | 7.30 | 1.07 | 0.7 |
| | V | 6.95 | 7.18 | 1.03 | -0.1 |
| | ka | 7.36 | 6.81 | 0.93 | 0.2 |
| | omega2(CL) | 32.52 | 30.53 | 0.94 | -5.9 |
| | omega2(V) | 33.69 | 33.63 | 1.00 | -6.4 |
| | omega2(ka) | 37.96 | 40.62 | 1.07 | -1.8 |
| | sigma2_prop(cp) | 22.31 | 17.89 | 0.80 | -0.3 |
| | sigma2_add(cp) (unresolved) | 219.23 | 97.89 | 0.45 | 7.6 |

All 400 fits converged. For fixed effects and BSV variances every ratio is between 0.90 and 1.10, within Monte Carlo uncertainty of agreement. The residual variances are where the FO information is conservative: the proportional variance's expected RSE is about 20% too large, and the additive variance, flagged `unresolved` (expected RSE above 30%), is estimated far more precisely than predicted, because its estimates are bounded below by zero and the linear approximation does not hold. Variance estimates are biased downwards by up to 6%, as expected for maximum-likelihood variance components.

## Limitations

- One model and one BSV level (30% CV). Larger BSV or strongly nonlinear models make the FO approximation less accurate.
- Every individual has the same design; designs that differ between individuals (sparse sampling with staggered times) are not evaluated.
- Diagonal Omega only; no covariance between random effects, no inter-occasion variability.
