# Next continuous-data implementation specification

Status: milestone 3 first batch implemented: means_se, means_ci, means_total_sd,
and aggregate_es_subgroups(). The earlier four routes retain their behavior.
MD and GLASS are now implemented for means_sd, means_se and means_ci.
See CONTINUOUS-MEASURES.md for the formulas and variance policy.

## First batch: recover the ordinary pooled-SD SMD

### A. means_se

Input: m1, se1, n1, m2, se2, n2. Each SE must describe its arm's unadjusted
arithmetic mean from independent observations, using SE=s/sqrt(n). An SE of a
contrast, adjusted mean, clustered estimator or repeated-measures change is not
eligible. Recover sd_i=se_i*sqrt(n_i), then invoke the existing means_sd engine.
Retain both reported SEs and reconstructed SDs in the audit record. This route
is supported by [Wilson's SE input page](https://www.campbellcollaboration.org/calculator/d-means-ses).

Acceptance: equality with direct SD input; unequal arm sizes; unchanged result
under positive unit changes; explicit rejection of ineligible SE interpretations.

### B. means_ci

Input: m1, lower1, upper1, n1, m2, lower2, upper2, n2, confidence levels and
explicit interval construction. Initial eligibility: unadjusted two-sided
Student-t intervals for individual arm means with df_i=n_i-1. Recover
se_i=(upper_i-lower_i)/(2*qt((1+level_i)/2, df_i)), then use route A.

The reported mean must agree with the interval midpoint within a declared
rounding tolerance. Preserve the tolerance and reconstruction in provenance.
Reject log-scale, asymmetric, bootstrap, adjusted and cluster-based intervals.
Do not infer the confidence level. Known normal-based intervals require a
separately explicit option and benchmark, not implicit replacement of t by z.
This route follows directly by inverting the declared CI construction; the
matching book equation, if present, remains to be identified.

Acceptance: generate t intervals from known means/SDs and recover the original
SMD/variance; test unequal confidence levels and sample sizes; fail incompatible
intervals rather than using their midpoint as an unreported mean automatically.

### C. means_total_sd

Input: both means and sample sizes, plus the sample SD across exactly the two
combined groups. This is not the within-group pooled SD. With N=n1+n2,

    SS_total = (N-1)*sd_total^2
    SS_between = n1*n2/N*(m1-m2)^2
    sp2 = (SS_total-SS_between)/(N-2)

Require strictly positive sp2, with a numerical policy that distinguishes
roundoff from contradictory reported summaries. Do not clip negative values to
an arbitrary positive number. Use the established correction and SMD variance
conventions after reconstruction. Inputs from additional groups are ineligible.
The [companion input page](https://www.campbellcollaboration.org/calculator/d-means-full-sample-sd)
identifies this reporting situation; the formula is an ANOVA identity.

Acceptance: recover known pooled variance from raw two-group synthetic data;
check unit invariance, unequal n, near-zero residual SS and contradictory inputs.

### D. disjoint subgroup aggregation

This needs a separate arm-aggregation helper rather than pretending each subgroup
is a separate independent study. Input: study, arm and subgroup identifiers,
subgroup means, SDs and sample sizes. Subgroups must partition an arm without
overlapping participants and refer to the same outcome/time.

    n = sum(n_j)
    m = sum(n_j*m_j)/n
    s2 = [sum((n_j-1)*s_j^2) + sum(n_j*(m_j-m)^2)]/(n-1)

The second term preserves variability between subgroup means. Keep a map from
source rows to reconstructed arms and then to effect IDs. The caller explicitly
chooses the two arms; the helper must not select the largest contrast. The
[companion subgroup page](https://www.campbellcollaboration.org/calculator/d-means-sd-subgroups)
provides the corresponding reporting scenario.

Acceptance: compare aggregation with raw-data recombination; reject duplicate
or explicitly overlapping subgroups; verify all contributing row IDs and count
sums. Overlap cannot be inferred from aggregate statistics, so require the
user's explicit design declaration.

## Remaining work within milestone 3

- Implemented raw mean difference: use the raw measurement scale and a matching arm-variance
  calculation. Define normal versus t interval policy explicitly; never apply a
  Hedges multiplier to a raw mean difference.
- Implemented Glass standardization: identify the control arm, distinguish equal-variance
  and heteroscedastic variance formulas, and use denominator-specific degrees
  of freedom. Specify when correction/variance are unavailable for small controls.
- Reported effect and SE/CI: require a declared metric and scale, preserve
  adjustment status, and avoid applying bias corrections twice.
- Regression routes: distinguish unadjusted binary-predictor identities from
  adjusted contrasts; standardized beta alone is insufficient for a general
  unadjusted SMD. Require a separately reviewed estimand/variance specification.

For the MD and Glass decisions, benchmark against the separately documented
MD, SMD1 and SMD1H definitions in the [official metafor reference](https://wviechtb.github.io/metafor/reference/escalc.html).
Do not select a convention solely to match a default from a different function.

## Architecture and completion criteria

Keep reconstruction separate from effect/variance calculation. Add normalized
intermediate quantities and source-row mappings without overwriting original
inputs. New methods get their own route IDs and explicit assumptions. Methods
are available through es_methods() only after implementation and validation.

All new routes require independent numerical benchmarks, equivalent-route and
unit-invariance checks, invalid-input diagnostics, documentation and a worked
mixed-reporting example. A precise source and variance specification is a
release requirement; a pending book crosswalk must remain labeled pending.
