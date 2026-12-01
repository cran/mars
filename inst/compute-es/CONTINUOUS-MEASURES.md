# MD and Glass specification (implemented 2026-09-13)

Both measures accept means_sd, means_se and means_ci for independent groups.
Reconstruction eligibility remains unchanged. Combined-sample SD and pooled-test
routes do not identify the separate arm variances needed by these implementations.
All sample sizes are integer >1; SDs are nonnegative.

## MD

Target: population mean1 minus mean2, in original outcome units.
Estimate: yi=m1-m2. Variance LS: v=s1^2/n1+s2^2/n2.
No common-variance assumption or bias correction. Explicit correction other than
none is rejected. d and df are NA; J=1. Zero/nonfinite variance is diagnosed.

## GLASS

Target: (population mean1 minus mean2)/population SD of the explicitly selected
reference arm r. Other arm o. Normal independent observations support the
reference-specific Hedges correction, including when population variances differ.

    nu = n_r-1
    d = (m1-m2)/s_r
    J = Gamma(nu/2)/(sqrt(nu/2)*Gamma((nu-1)/2))
    yi = J*d

The reference SD must be positive. Approximate J=1-3/(4*nu-1) and no correction
(J=1) are alternatives. At nu<=1 corrected estimates are unavailable; raw d is
retained. At nu<=2 the ratio has no finite normal-theory second moment, so only
an available point estimate is retained, without variance/interval.

Named variance approximations:

- HET (default, allows unequal variances):
  (s_o/s_r)^2/(n_o-1)+1/(n_r-1)+yi^2/(2*(n_r-1)).
- LS (equal population variances): 1/n1+1/n2+yi^2/(2*n_r).
- J2_LS (equal population variances): J^2*(1/n1+1/n2+d^2/(2*n_r)).

These match metafor's SMD1H, SMD1 LS and SMD1 LS2 respectively. HET is a
specified approximation, not an exact finite-sample variance estimator. All
output confidence intervals use normal Wald quantiles, including MD.

## Sources and validation

[metafor official escalc documentation](https://wviechtb.github.io/metafor/reference/escalc.html),
MD, SMD1 and SMD1H; source implementation checked against installed metafor.
Hedges (1981), DOI 10.3102/10769986006002107, reference-SD ratio correction.
Exact Appendix B equation mapping remains pending; these additions do not
establish book coverage.

Tests compare independent formulas and matching-convention metafor estimates,
arm reversal with the same physical reference, positive unit changes, mixed
measures and route provenance, SD/SE/CI equivalence, and small/invalid controls.
The expanded vignette executes both individual and mixed-measure examples.

## Joint covariance-compatible variance

SMD and GLASS from means_sd/means_se/means_ci now also support the explicit
`variance_method="JOINT_DELTA"`. It propagates joint sample-mean and sample-SD
uncertainty under normality and enables compute_es_covariance. It does not
change LS/J2_LS/HET defaults. Exact gradients and marginal/cross-effect formulas
are in [COVARIANCE.md](COVARIANCE.md), section 4. This is an approximation even
when the exact gamma-ratio correction is selected.
