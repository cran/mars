# Sampling covariance of effect sizes

Implemented interface: `compute_es_covariance()`. Formula version:
`shared_independent_arms.v1`, `joint_arm_summary_delta.v1`, or
`pearson_common_sample.v1`, recorded in `covariance_provenance$method`.

## Scope and input contract

| Family | Supported dependence | Additional inputs |
|---|---|---|
| MD, ROM | Shared arms; multiple outcomes/times within arms | Individual-outcome correlations for repeated measurements |
| SMD, GLASS | Shared arms; multiple outcomes/times within arms | `variance_method="JOINT_DELTA"`; separate arm SDs or eligible reconstructions; outcome correlations for repeated measurements |
| OR, RR, RD | Shared arms; multiple binary outcomes/times within arms | Joint-event counts for repeated measurements |
| PR, PLO, PLN | Reused samples; multiple binary outcomes/times within a sample | `arm1` identifies the sample; joint-event counts for repeated measurements |
| IRR | Shared arms; multiple event counts within arms | Supplied **sampling covariance of aggregate counts** for repeated measurements |
| COR, ZCOR | Correlations of distinct or shared variables in one complete sample | Complete Pearson correlation matrix, variable identities, common sample size |

Identifier arguments use the same column lookup convention as `compute_es()`: a
scalar string matching a data column selects that column. Use distinct literal
labels when supplying scalar study/arm/outcome names.

One measure per call. Independent studies must be declared explicitly. For arm
methods, distinct arm IDs must identify disjoint independent participants. An
arm/outcome/time tuple identifies one measurement; identical tuples across effects
must have identical summaries, including any applied corrections. The effect
orientation is arm1 minus arm2; log ratios follow the same order.

For multiple measurements within an arm, declare `same_participants=TRUE`.
Continuous and binary measurements must have equal sample sizes within the arm:
we do not infer that unequal sizes represent partial overlap. For IRR, the user
asserts the same cohort; exposures can differ, and count covariance must account
for the actual observation periods and count process. Missing pair dependence
is an error, including pairs whose dependence is believed to be zero.

For COR/ZCOR, declare `common_sample=TRUE`. All variables in a study's supplied
matrix must come from the same complete sample; every effect's n must agree and
be at least 5. Shared **variables** do not mean partially overlapping
**participant samples**. Neither case licenses pairwise-deletion approximations.

Partial participant overlap, clustered sampling, paired treatment contrasts,
partial/semipartial correlations, adjusted regression/survival effects and
covariance across different effect-size families remain unsupported here.

## 1. Shared-arm contrasts

Let $A_{ih}$ be +1 for arm 1 and -1 for arm 2 of effect i, and zero otherwise.
For single-group proportions there is one +1 entry. With independent arm
contributions $u_h$ and variances $q_h$,

$$y=A u,\qquad V=A\operatorname{diag}(q_h)A^T.$$

Here $a$ denotes events, $b$ non-events, $n=a+b$, $p=a/n$, $m$ a sample mean,
$s$ a sample SD, and $T$ a fixed person-time exposure.

| Measure | Arm contribution $u$ | Plug-in variance $q$ |
|---|---|---|
| MD | $m$ | $s^2/n$ |
| ROM | $\log(m)$ | $s^2/(n m^2)$ |
| OR / PLO | $\log[p/(1-p)]$ | $1/a+1/b$ |
| RR / PLN | $\log(p)$ | $1/a-1/n$ |
| RD / PR | $p$ | $p(1-p)/n$ |
| IRR | $\log(a/T)$ | $1/a$ |

MD and raw-proportion variances use direct sampling identities with estimated
population moments. Log quantities use first-order approximations. OR/RR/IRR/ROM
are computed on the log analysis scale. PLO and PLN are logit/log proportions.
A shared arm on opposite sides of two contrasts contributes negative covariance.

The one-measurement shared-arm method for MD/OR/RR/RD/ROM/IRR is retained.
Continuity corrections must represent each shared arm consistently; an arm cannot
have 0.5 added in one contrast and not in another. Compatible corrected single
measurements are supported. Original counts are never overwritten.

## 2. Multiple binary outcomes or times

For two binary measurements j and k on the **same n participants**, let $a_j$ and
$a_k$ be marginal event counts and $a_{jk}$ the count of participants with both
events. Write $p_j=a_j/n$ and $p_{jk}=a_{jk}/n$. Independence across participants
implies

$$B_{jk}=\widehat{\operatorname{Cov}}(\hat p_j,\hat p_k)
=\frac{p_{jk}-p_jp_k}{n},\qquad B_{jj}=\frac{p_j(1-p_j)}{n}.$$

For different independent arms or studies, B is zero. Transform the probabilities
using

$$f'(p)=\begin{cases}
1 & \text{PR or RD},\\
1/p & \text{PLN or RR},\\
1/[p(1-p)] & \text{PLO or OR}.
\end{cases}$$

If effect i uses measurement h with sign $A_{ih}$, set
$D_{ih}=A_{ih}f'(p_h)$. The implemented formula is

$$V=D B D^T.$$

Thus, for example, two log risk ratios from the same treatment and control
participants have covariance

$$\operatorname{Cov}(y_j,y_k)\approx
\frac{p_{T,jk}-p_{T,j}p_{T,k}}{n_Tp_{T,j}p_{T,k}}+
\frac{p_{C,jk}-p_{C,j}p_{C,k}}{n_Cp_{C,j}p_{C,k}}.$$

This is **sampling covariance**, not the individual-outcome correlation itself.
The raw Bernoulli covariance identity is exact at population probabilities;
substituting sample proportions is a plug-in estimate, and the log/logit steps
are first-order approximations.

Joint counts must be integers satisfying the complete 2x2 table bounds:

$$\max(0,a_j+a_k-n)\le a_{jk}\le\min(a_j,a_k).$$

B must also be positive semidefinite (PSD). These tests are necessary but not
sufficient for compatibility with one joint Bernoulli distribution when there are
three or more outcomes. Supply counts derived from coherent participant records.
The implementation does not infer a multivariate binary distribution.

Joint reconstruction rejects any measurement with an **actually applied**
continuity correction. A policy of `add_half` that did not change any cells is
not itself an obstacle. Joint pseudo-count allocation is not defined, so corrected
marginals are never combined with uncorrected joint counts.

### Example: two odds ratios from the same participants

```r
dat <- data.frame(outcome=c("response", "remission"),
                  e1=c(25,30), b1=c(75,70), e2=c(20,25), b2=c(80,75))
es <- compute_es(dat, measure="OR", design="independent_groups",
  input="binary_counts", events1=e1, non_events1=b1,
  events2=e2, non_events2=b2, zero_cell="none")
joint <- data.frame(study_id="s1", arm_id=c("T","C"),
  outcome1="response", time1="post", outcome2="remission", time2="post",
  joint_events=c(14,8))
es <- compute_es_covariance(es, study_id="s1", arm1="T", arm2="C",
  outcome_id=outcome, time_id="post", independent_arms=TRUE,
  independent_studies=TRUE, same_participants=TRUE, dependence=joint)
es$sampling_covariance
```

For PR/PLO/PLN, compute `design="single_group", input="proportion_counts"`,
pass events and n_total, use only arm1, and supply joint counts for that sample.
A sample ID alone identifies reuse of an identical outcome/time; it does not
identify the dependence between different measurements.

## 3. Incidence ratios

Let $N_h$ be an aggregate event count, with fixed exposure $T_h$, and
$u_h=\log(N_h/T_h)$. The marginal model is Poisson:

$$B_{hh}=\widehat{\operatorname{Var}}(N_h)=N_h.$$

For repeated counts, the caller supplies $B_{hk}=\operatorname{Cov}(N_h,N_k)$
on the **count scale**, not a log-rate correlation or a covariance of rates.
With signed derivatives $D_{ih}=A_{ih}/N_h$,

$$V=D B D^T.$$

For shared count components this gives $1/N_h$. For repeated log incidence ratios
in the same two arms it gives

$$\operatorname{Cov}(y_j,y_k)\approx
\frac{B_{T,jk}}{N_{T,j}N_{T,k}}+
\frac{B_{C,jk}}{N_{C,j}N_{C,k}}.$$

The supplied off-diagonals must be consistent with Poisson marginal variances
and form a PSD B. The check does not prove a valid joint count distribution;
that is part of the supplied model's assumptions. The function treats supplied
covariances as fixed plug-in inputs and does not propagate their estimation
uncertainty. Marginal overdispersion, random exposures and cluster-level
corrections require a different model.

For example, a bivariate Poisson common-component model $N_j=U+U_j$,
$N_k=U+U_k$ with independent Poisson components has
$\operatorname{Cov}(N_j,N_k)=\operatorname{Var}(U)$. This illustrates why the
number of people with both outcomes is generally insufficient for recurrent
counts. No common-component model is fitted automatically.

Use the same `dependence` identifiers as the binary example, with
`count_covariance` in place of `joint_events`. Repeated measurements with actual
pseudo-count corrections are rejected.

## 4. Continuous summaries, SMD and Glass delta

Within an arm, assume independent participants with a multivariate-normal outcome
vector. Let $r_{jk}$ be the individual-level correlation and $s_j,s_k$ the sample
SDs. For n complete observations, the plug-in normal-summary covariance is

$$M_{jk}=\widehat{\operatorname{Cov}}(\bar X_j,\bar X_k)
=\frac{r_{jk}s_js_k}{n},$$

$$Q_{jk}=\widehat{\operatorname{Cov}}(s_j^2,s_k^2)
=\frac{2r_{jk}^2s_j^2s_k^2}{n-1},$$

$$\operatorname{Cov}(\bar X_j,s_k^2)=0.$$

The last identity uses joint normality. The variance identity follows from the
Wishart covariance of sample covariance elements. Different independent arms
have zero cross covariances. Set $\Sigma=\operatorname{blockdiag}(M,Q)$ in the
order **all means, then all sample variances**. Supplied within-arm correlation
matrices must be PSD; no independence is inferred for omitted measurement pairs.

For a standardized effect i, define

$$\Delta_i=m_{i1}-m_{i2},\quad q_i=\sum_h w_{ih}s_h^2,
\quad d_i=\Delta_i/\sqrt{q_i},\quad y_i=J_i d_i.$$

- **SMD:** $w_{i1}=(n_{i1}-1)/\nu_i$, $w_{i2}=(n_{i2}-1)/\nu_i$,
  $\nu_i=n_{i1}+n_{i2}-2$; other weights zero.
- **GLASS:** weight 1 on the explicitly chosen reference arm, zero otherwise;
  $\nu_i=n_{\mathrm{reference}}-1$.
- `correction="none"`: $J_i=1$.
- `hedges_exact`: $J_i=\Gamma(\nu_i/2)/[\sqrt{\nu_i/2}\Gamma((\nu_i-1)/2)]$.
- `hedges_approx`: $J_i=1-3/(4\nu_i-1)$.

Treat n, the weights and J as fixed. The nonzero analytic derivatives are

$$\frac{\partial y_i}{\partial m_{i1}}=\frac{J_i}{\sqrt{q_i}},\qquad
\frac{\partial y_i}{\partial m_{i2}}=-\frac{J_i}{\sqrt{q_i}},\qquad
\frac{\partial y_i}{\partial s_h^2}=-\frac{y_iw_{ih}}{2q_i}.$$

Stack these in D and compute **$V=D\Sigma D^T$**. In expanded form,

$$V_{ij}=\frac{J_iJ_j}{\sqrt{q_iq_j}}
\sum_{h,k} A_{ih}A_{jk}M_{hk}
+\frac{y_i y_j}{4q_iq_j}\sum_{h,k}w_{ih}w_{jk}Q_{hk}.$$

The resulting marginal variance is

$$V_{ii}=\frac{J_i^2}{q_i}\left(\frac{s_{i1}^2}{n_{i1}}+
\frac{s_{i2}^2}{n_{i2}}\right)
+\frac{y_i^2}{2q_i^2}\sum_h\frac{w_{ih}^2s_h^4}{n_h-1}.$$

For GLASS this simplifies to

$$V_{ii}=J_i^2\frac{s_{i1}^2/n_{i1}+s_{i2}^2/n_{i2}}{s_r^2}
+\frac{y_i^2}{2(n_r-1)}.$$

These are the formulas selected by **`variance_method="JOINT_DELTA"`** in
`compute_es()`. They are first-order plug-in approximations, not exact
finite-sample standardized-effect covariances. An exact Hedges multiplier does
not make the delta variance exact. Existing small-standardizer-df safeguards
remain: no usable SMD/Glass variance at denominator df <= 2.

Separate arm SDs must be available through `means_sd`, `means_se` or `means_ci`.
A pooled t/F/p or combined-sample SD alone does not identify the needed arm
summaries. The method permits unequal observed SDs. Unequal population SDs also
require care about the interpretation and comparability of the standardized
estimand; covariance computation does not establish network consistency.

Existing LS, J2_LS and HET formulas differ from JOINT_DELTA. Their defaults do not
change, and the covariance function rejects these choices for SMD/GLASS instead
of replacing diagonals or rescaling off-diagonals.

For repeated MD, the mean derivative is the contrast sign; for repeated ROM it
is the sign divided by the mean. Both use the M block above and have zero
sample-variance derivatives.

### Example: shared-control SMDs

```r
dat <- data.frame(a=c("T1","T2"), b="C", m1=c(12,13), m2=10,
                  sd1=3, sd2=2, n1=30, n2=25)
es <- compute_es(dat, measure="SMD", design="independent_groups",
  input="means_sd", m1=m1, m2=m2, sd1=sd1, sd2=sd2, n1=n1, n2=n2,
  variance_method="JOINT_DELTA")
es <- compute_es_covariance(es, study_id="s1", arm1=a, arm2=b,
  outcome_id="score", time_id="post", independent_arms=TRUE,
  independent_studies=TRUE)
es$sampling_covariance
```

GLASS uses the same interface with `measure="GLASS", reference_group=2` (or 1).
For repeated outcomes, add a dependence table with `correlation` and declare
`same_participants=TRUE`. Different arms can have different outcome correlations.

## 5. Pearson correlations and Fisher z

Let R be the complete Pearson correlation matrix for a common sample of n
independent multivariate-normal observations. For correlations $r_{ab}$ and
$r_{cd}$ (variables may be shared), define the normal-theory kernel

$$\begin{aligned}
K_{ab,cd}={}&r_{ac}r_{bd}+r_{ad}r_{bc}
-r_{ab}(r_{ac}r_{ad}+r_{bc}r_{bd})\\
&-r_{cd}(r_{ac}r_{bc}+r_{ad}r_{bd})\\
&+\tfrac12 r_{ab}r_{cd}
(r_{ac}^2+r_{ad}^2+r_{bc}^2+r_{bd}^2).
\end{aligned}$$

The implemented covariance conventions are

$$V^{\mathrm{COR}}_{ab,cd}=\frac{K_{ab,cd}}{n-1},\qquad
V^{\mathrm{ZCOR}}_{ab,cd}=
\frac{K_{ab,cd}}{(n-3)(1-r_{ab}^2)(1-r_{cd}^2)}.$$

These match `metafor::rcalc()` conventions and `compute_es()` marginals:
$(1-r^2)^2/(n-1)$ and $1/(n-3)$. They are approximations, not exact sampling
covariances. The n-3 denominator is the specialized Fisher convention;
`transform_es(COR_result, "fisher_z")` instead retains the delta denominator n-1.

The implementation independently evaluates the same kernel through sample
covariances: for unique elements of S,
$W_{uv,wx}=R_{uw}R_{vx}+R_{ux}R_{vw}$, with derivatives 1 for $S_{ab}$ and
$-r_{ab}/2$ for each of $S_{aa},S_{bb}$. Thus $K=G W G^T$.
Tests compare this construction with the expanded expression above and rcalc.

All needed correlations must be present, named, finite and mutually consistent;
missing entries are not replaced with zero. Source r values must match R.
The implementation requires n >= 5 and does not average different sample sizes.

```r
R <- matrix(c(1,.3,.4, .3,1,.5, .4,.5,1), 3,3,
            dimnames=list(c("x","y","z"),c("x","y","z")))
dat <- data.frame(v1=c("x","x"), v2=c("y","z"), r=c(.3,.4), n=100)
es <- compute_es(dat, measure="ZCOR", design="independent_observations",
                 input="correlation", r=r, n_total=n)
es <- compute_es_covariance(es, study_id="s1", variable1=v1, variable2=v2,
  correlation_matrices=list(s1=R), common_sample=TRUE, independent_studies=TRUE)
es$sampling_covariance
```

## Validation, provenance and downstream use

Every result retains original data, normalized inputs, point estimates, marginal
variances, correction choices and display intervals. V has effect-ID row/column
names. Its diagonal must agree with `data$vi`; existing attached covariance cannot
be overwritten with a different matrix. Named study blocks and matrix rank are
returned. New joint-arm provenance includes the component identity table,
original/used summaries, dependence inputs, primitive covariance and analytic
Jacobian, so users can reconstruct the calculation exactly.

Symmetry, finiteness and PSD are checked. Numerical PSD tolerance permits tiny
floating-point negative eigenvalues; the matrix is never projected or repaired.
Singular matrices from redundant contrasts or duplicate effects are retained.
Fitting routines that require an invertible V need a nonredundant contrast set.

`transform_es()` propagates the attached V. The existing network fitter can use
it explicitly; map `treatment_1=arm2`, `treatment_2=arm1`, because its direction is
`treatment_2-treatment_1`. Covariance support does not establish that effects
from different outcomes or standardizers belong in one network model. Ordinary
`mars()` routes are not redirected through separate covariance constructors.

Automated tests cover formula agreement, marginal agreement, source preservation,
positive/negative covariance, reversed contrasts, row order, independent study
blocks, singular contrasts, impossible/missing dependence, continuity corrections,
reference-arm choices, reconstruction routes, units and transformation propagation.
Reference comparisons use `metafor::rcalc()` and the existing joint-normal network
implementation. `validation/covariance-check.R` adds reproducible normal, binary
and Poisson simulation checks; it is deliberately separate from routine tests.

### Reproducible simulation results

Seed 9162026, 6,000 replications. Independent raw multivariate-normal arms
(n=250 per arm) validate SMD/GLASS; complete bivariate Bernoulli samples (n=400)
validate the binary routes; a bivariate Poisson common-component model validates
IRR; normal samples (n=250) validate COR/ZCOR. The script specifies all population
parameters. Ratios below are empirical sampling covariance divided by covariance
computed at the generating summary values, not averaged fitted covariances.

| Measure | Variance 1 ratio | Variance 2 ratio | Cross-covariance ratio |
|---|---:|---:|---:|
| SMD | 0.9783 | 1.0154 | 0.9705 |
| GLASS | 0.9738 | 1.0208 | 0.9682 |
| PR | 0.9929 | 1.0151 | 1.0840 |
| PLO | 1.0036 | 1.0216 | 1.0888 |
| PLN | 1.0077 | 1.0240 | 1.0888 |
| OR | 1.0081 | 1.0344 | 1.0774 |
| RR | 1.0128 | 1.0366 | 1.0817 |
| RD | 0.9947 | 1.0273 | 1.0648 |
| IRR | 1.0177 | 0.9936 | 1.0938 |
| COR | 0.9874 | 1.0101 | 0.9756 |
| ZCOR | 0.9869 | 1.0075 | 0.9746 |

The script's 12% relative discrepancy threshold is a regression safeguard for
these seeded scenarios, not an accuracy guarantee. Results include Monte Carlo
variation and first-order approximation error; they do not assess sparse events,
small reference groups, nonnormal outcomes or incomplete follow-up.

## Sources and derivations

- Steiger, J. H. (1980). Tests for comparing elements of a correlation matrix.
  *Psychological Bulletin*, 87, 245–251. [DOI](https://doi.org/10.1037/0033-2909.87.2.245).
- Oehlert, G. W. (1992). A note on the delta method.
  *The American Statistician*, 46(1), 27–29. [DOI](https://doi.org/10.1080/00031305.1992.10475842).
  The binary/count and standardized-summary derivations above apply Jacobian
  propagation to their own primitive covariances.
- [metafor escalc documentation](https://wviechtb.github.io/metafor/reference/escalc.html):
  marginal estimands and existing LS/HET conventions. JOINT_DELTA is a separately
  named normal-summary approximation, not an assertion of equality to LS/HET.
- The binary covariance follows directly from Cov(X,Y)=E(XY)-E(X)E(Y) and
  independence across participants. The Poisson extension propagates a supplied
  joint count covariance rather than estimating it from marginal counts.
- The normal-summary identities follow from normal sample-mean/sample-covariance
  independence and Cov(S_ab,S_cd)=(Sigma_ac Sigma_bd+Sigma_ad Sigma_bc)/(n-1).

This work does not complete the pending Appendix B equation crosswalk.


## Computation coordinates and aggregated inputs

Continuous joint calculations propagate standardized mean fluctuations (divided
by each arm/measurement SD) and sample-variance fluctuations (divided by that
SD squared). Zero-SD components are constant and contribute zero uncertainty.
The primitive covariance and Jacobian returned in provenance use these same
coordinates, with `primitive_coordinates` and `primitive_sd_scales` documenting
the scaling. Their product still gives V; the displayed raw-summary formulas
above describe the equivalent mathematical covariance. This avoids intermediate
fourth-power overflow without repairing or changing the requested marginals.

`aggregate_es_subgroups()` retains subgroup rows in `original_data` and stores
one reconstructed comparison per effect in `effect_data`. Covariance identifiers
for these objects are resolved against `effect_data`. Choose JOINT_DELTA during
SMD aggregation before constructing covariance. Repeated outcomes still require
explicit complete-participant and dependence declarations; aggregation alone
supplies neither.
