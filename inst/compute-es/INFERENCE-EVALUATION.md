# Inference evaluation: scope and limits

The audit evaluated one independent, multivariate-normal, random-X OLS design:
z~N(0,1), x=.5z+sqrt(.75)e_x, y=.4x+.6z+e_y, independent standard-normal errors.
4,000 replications per n, seed 9132026. Predictor count=2. True semipartial r is
.4*sqrt(.75)/sqrt(1.76), partial r is .4*sqrt(.75)/sqrt(1+.16*.75).

| Nominal 95% interval | Coverage n=30 | Coverage n=200 |
|---|---:|---:|
| PCOR | 91.85% | 94.45% |
| ZPCOR | 94.88% | 94.65% |
| SPCOR | 92.58% | 94.48% |
| ZSPCOR | 93.68% | 94.63% |

Monte Carlo standard error near 95% coverage is approximately .35 percentage
points. These results are not universal operating characteristics. Mean SPCOR
variance/empirical variance was .893 at n=30 and .985 at n=200. An independent
Gaussian sample-covariance delta calculation agreed with the implemented SPCOR
formula (n times variance .5542355 at the population matrix). The distinction
between semipartial, partial and bivariate sampling distributions is retained.

A sparse-binomial PR audit used 10,000 replications per condition, n=30. At true
p=.01 only 25.4% of rows had usable Wald variances; coverage conditional on these
rows was 99.84%. At p=.10, 95.66% were usable with 84.18% conditional coverage;
at p=.50 all were usable with 95.81% coverage. Conditional coverage omits the
unavailable rows and should not be interpreted as a whole-procedure guarantee.
Removing boundary studies can select on their observed outcome.

As an alternative interval evaluation, exact enumeration of the binomial count
space gives the following Wilson score interval coverage, using ALL counts:

| n=30, true p | Wilson nominal 95% coverage |
|---|---:|
| .01 | 96.3852% |
| .10 | 97.4173% |
| .50 | 95.7226% |

This evaluation supports considering separate binomial interval/likelihood
methods. It does not justify reverse-engineering a sampling variance from a
Wilson interval or silently changing inverse-variance meta-analysis. No new
Wilson, bootstrap, exact or likelihood analysis method is enabled by this
update. Existing formulas and normal-Wald intervals remain explicit, accompanied
by inference cautions and the transformation API's distinct uncertainty labels.

Reproduce the OLS simulation and Wilson enumeration with
validation/inference-check.R after installing this package version (or loading
it with pkgload). The simulation is intentionally not part of every unit-test
run. The deterministic transformation regression tests check derivative formulas,
full covariance propagation, source preservation and direct ZSPCOR equivalence.

Wilson formula reference: [NIST confidence intervals for proportions](https://www.itl.nist.gov/div898/handbook/prc/section2/prc241.htm).
