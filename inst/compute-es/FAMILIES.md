# Additional effect-size families (implemented 2026-09-13)

These are native calculations; metafor is used only as a test reference.
All routes require an explicit design and input. correction="none" and
variance_method="LS" are the defaults for these families; other choices are
rejected. No automatic design inference or statistic selection is performed.
All confidence intervals use normal Wald quantiles on the analysis scale.
All listed sampling variances are plug-in approximations except where stated.

## Correlations

Design independent_observations; input correlation, r and n_total=n.
Independent bivariate-normal observations, Pearson correlation, no attenuation
correction. Require integer n>=2; n<=3 yields point only; perfect correlations
have no usable variance (Fisher z is also unavailable).

| Measure | yi | vi |
|---|---|---|
| COR | r | (1-r²)²/(n-1) |
| ZCOR | atanh(r) | 1/(n-3) |

## Partial and semipartial correlations

Design ordinary_regression. predictors=k counts all slopes, including the
focal predictor, excluding the intercept. nu=n-k-1 must be positive.
Input correlation accepts reported partial/semipartial r. Input regression_t
requires signed t and explicit df=nu, from ordinary OLS with an intercept,
independent observations and the ordinary OLS SE. Robust, clustered, weighted,
mixed-model and generalized-model t statistics are ineligible.

- Partial reconstruction: r=t/sqrt(t²+nu).
- Semipartial reconstruction: r=t*sqrt((1-R²)/nu).

R² is the full model's unadjusted coefficient of determination, not adjusted R².
It is required for both semipartial routes. Require 0<=R²<1 and r²<=R²; when
k=1, r² must equal R². Optional r_digits/r_squared_digits distinguish
nearest-rounding compatibility from contradictions: compatible but inconsistent
reported points retain yi with rounding_ambiguous and unavailable vi, without
replacing either input. The semipartial correlation removes other predictors from
the focal predictor while retaining the original outcome scale; its square is
the increment in R² attributable to the focal predictor.

| Measure | yi | vi |
|---|---|---|
| PCOR | r | (1-r²)²/(n-k) |
| ZPCOR | atanh(r) | 1/(n-k-2), requires n-k-2>0 |
| SPCOR | r | [(1-R²)²+(R²-r²)(1-R²+r²)]/n |
| ZSPCOR | atanh(r) | SPCOR variance / (1-r²)² |

Normal-theory, large-sample approximations; semipartial variance uses the
random-X multivariate-normal convention. Fisher transformation is not variance
stabilizing for semipartial correlation. Effects with different adjustment sets
are not automatically comparable; retain model covariates in original_data.
No covariances among coefficients or overlapping samples are inferred.

## Binary comparisons

Design independent_groups, input binary_counts. a=events1, b=non_events1,
c=events2, d=non_events2. N1=a+b, N2=c+d, p1=a/N1, p2=c/N2.
Independent binomial samples; nonnegative integer cells, positive arm totals.

| Measure | yi (analysis scale) | vi |
|---|---|---|
| OR | log(a/b)-log(c/d) | 1/a+1/b+1/c+1/d |
| RR | log(p1)-log(p2) | 1/a-1/N1+1/c-1/N2 |
| RD | p1-p2 | p1(1-p1)/N1+p2(1-p2)/N2 |

zero_cell is mandatory. none preserves counts. add_half adds 0.5 to ALL four
cells only when at least one is zero; estimates and variances then use these
adjusted cells/totals. The original counts and policy remain in inputs, and the
application is recorded in reconstruction$note. RD requires none. Both-zero
event arms yield uninformative OR/RR even with correction; OR also excludes
both-all-event arms. Other undefined/infinite estimates and zero variances
receive diagnostics. A correction is a sensitivity choice, not an exact sparse
binomial method. Events must have the same substantive meaning across arms.

## Proportions

Design single_group, input proportion_counts; x=events, n=n_total, p=x/n.
Independent Bernoulli observations; integer 0<=x<=n, n>0.

| Measure | yi | vi |
|---|---|---|
| PR | p | p(1-p)/n |
| PLO | log(p/(1-p)) | 1/x+1/(n-x) |
| PLN | log(p) | 1/x-1/n |

zero_cell is mandatory. PR requires none. For PLO/PLN, add_half acts only at
x=0 or x=n: add 0.5 to events and non-events, giving n+1. None leaves boundary
estimates/variances unavailable where the formulas are undefined or zero. Raw
Wald limits are not clipped; log proportion upper limits can exceed 1 after
back-transformation. These are not Wilson, exact binomial or likelihood intervals.

## Incidence, response and hazard ratios

- IRR: design independent_groups, input incidence_counts; independent Poisson
  counts x1,x2 and positive comparable exposures T1,T2. yi=log(x1/T1)-log(x2/T2),
  vi=1/x1+1/x2. With mandatory zero_cell=add_half, add 0.5 to both event counts
  only when one is zero; exposure is unchanged. Both-zero counts are
  uninformative. No adjustment for overdispersion or dependence is inferred.
- ROM: design independent_groups; means_sd, means_se or means_ci, using the
  previously specified reconstruction rules. Means must be positive and measured
  on a meaningful ratio scale. yi=log(m1)-log(m2),
  vi=s1²/(n1*m1²)+s2²/(n2*m2²). No small-sample correction. Large-sample delta
  approximation; same-unit rescaling leaves both estimate and variance unchanged.
- HR: design survival, input reported_log_se. estimate must be a reported log
  hazard ratio and estimate_se its positive SE on the log scale. yi=estimate,
  vi=estimate_se². adjustment must be adjusted or unadjusted. This preserves a
  reported model result; it does not reconstruct HRs from risks or event counts.
  The model and adjustment variables should remain in original_data. A common
  hazard-ratio interpretation requires a suitable proportional-hazards model.

## Output, sources and validation

Analysis uses data$yi with data$vi. display back-transforms estimates and limits
using tanh, exp or inverse logit; it does not supply transformed-scale sampling
variances. Display scale labels and diagnostics flag overflow, underflow and
out-of-bounds Wald limits without replacing valid analysis-scale results.
Raw-scale Wald limits are preserved, including out-of-bounds limits.
Never pool different metrics or pair display estimates with data$vi.

Primary reference: [metafor escalc documentation](https://wviechtb.github.io/metafor/reference/escalc.html)
and its [maintainer source](https://github.com/wviechtb/metafor/blob/master/R/escalc.r),
matching LS definitions; verified against installed metafor 4.8.0.
Partial/semipartial references listed there include Aloe and Becker (2012),
Aloe and Thompson (2013), and Aloe (2014). Predictor count includes the focal
predictor, consistent with current metafor; older conventions counted controls.
Exact Lipsey-Wilson Appendix B equation equivalence remains unverified.

Tests cover independent formulas, matching reference software, OLS/raw-data
reconstruction, arm reversal, unit changes, boundary and missing-input policies,
original-input retention, mixed-family route provenance, and back-transformation.

Variance formulas and construction types are now included in per-row provenance.
See TRANSFORMATIONS.md for explicit delta propagation and INFERENCE-EVALUATION.md
for the scope of small-sample validation. inference_notes do not exclude rows.
