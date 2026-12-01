# Transformation and audit follow-up specification

Implemented 2026-09-13. transform_es is separate from compute_es. It retains
original_result and produces target-scale estimates, first-order delta variances
and target-scale normal Wald intervals. For interpretation alone, compute_es's
display continues to transform the source confidence endpoints.

Named scalar maps and analytic derivatives:

| Map | Domain | Derivative |
|---|---|---|
| fisher_z | correlation scale, -1<y<1 | 1/(1-y²) |
| inverse_fisher | matching Fisher scale, finite y | 1-tanh(y)² |
| log | y>0 | 1/y |
| exp | finite y, representable result | exp(y) |
| logit | 0<y<1 | 1/[y(1-y)] |
| inverse_logit | finite y | p(1-p), p=logistic(y) |

Named Fisher maps preserve distinctions among Pearson, partial and semipartial
scales. They reject a second forward Fisher transformation on Fisher-scale
input. Direct ZSPCOR and transform_es(SPCOR,"fisher_z") agree on both yi and vi.
ZSPCOR uses its R²-dependent semipartial variance divided by (1-r_sp²)²; it never
uses the Pearson or partial-correlation Fisher variance. This does not imply
normality or variance stabilization of the semipartial sampling distribution.

Specialized conventions remain distinct. COR-to-z delta yields 1/(n-1), while
compute_es(ZCOR) uses 1/(n-3). PCOR-to-z delta yields 1/(n-k), while direct ZPCOR
uses 1/(n-k-2). Transforming d to J*d with fixed n multiplies its variance by J²;
this does not silently replace the separately named g-LS convention.

Scalar propagation: v_new = (f'(yi))² vi. A supplied full covariance uses
V_new = diag(f'(yi)) V diag(f'(yi)). If only marginal variances are known, no
cross-effect covariance matrix is manufactured. Multivariate custom functions
require an analytic output-by-input Jacobian D and full V, giving D V Dᵀ.
Any additional uncertain conversion parameters must also appear in the source
vector and covariance matrix. Cross-metric model assumptions remain explicit
caller responsibilities.

V is validated for dimensions, names, symmetry, positive semidefiniteness and
agreement with known source marginal variances. Both row and column names must
match source effect IDs if named; unnamed V uses source order. Full supplied V
may supply a previously unknown marginal variance. No nearest-positive-definite
repair is applied. Failed scalar rows leave their covariance rows/columns NA,
while valid sub-blocks remain available.

Custom scalar functions require analytic derivative and explicit target_scale.
Multivariate functions require analytic jacobian, explicit target_scale and
optional unique output_ids. Custom derivative correctness is the caller's
responsibility; the library validates shape/finiteness and records derivatives.
Zero derivatives/Jacobian rows are diagnosed, not assigned zero inverse-variance
uncertainty. Underflow, overflow and domain failures retain available point
estimates when possible. No generic second-order or bootstrap method is inferred.

Other audit fixes:

- MD retains a defined mean difference when no positive finite variance exists.
- display has measure, analysis_scale, display_scale, status and message.
  Overflow/underflow or out-of-range Wald limits do not change valid analysis
  values. These are display diagnostics, distinct from analysis diagnostics.
- Per-row provenance records the variance formula and construction type.
- inference_notes describe screening cautions without changing status or
  excluding rows. Thresholds (<30 effective observations/df, <5 counts) are
  heuristics rather than validated safety boundaries.
- r_digits and r_squared_digits specify nearest decimal rounding for reported
  semipartial summaries. Feasible rounding intervals distinguish ambiguity
  from contradiction. No unique coherent estimate/variance is invented: an
  inconsistent point pair compatible with rounding receives rounding_ambiguous,
  preserving the reported effect and original inputs with unavailable vi.

For delta-method variance and covariance propagation, see
[Oehlert (1992)](https://doi.org/10.1080/00031305.1992.10475842).
See the [effect-size conventions](https://wviechtb.github.io/metafor/reference/escalc.html)
for the software comparison.
