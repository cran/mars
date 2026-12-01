# compute_es coverage and implementation roadmap

Current implementation: native engines covering 18 measures and 34 measure/input combinations, a disjoint-subgroup helper, formula registry, auditable result
object, numerical tests and tutorial.
Use `es_methods()` for the implemented route specifications and sources.

The preliminary inventory is in `FORMULA-INVENTORY.json`: 18 book subsection
locations and all 47 numbered companion-calculator entries, with nine entries
mapping to implemented compute_es routes and one entry to the subgroup helper.
The independently sourced extensions, including other families, are tracked separately. `SOURCE-REVIEW.md` distinguishes checked
evidence from provisional links and flags displayed-formula conflicts.
`NEXT-CONTINUOUS-SPEC.md` specifies the next reconstruction routes.

This is not an exhaustive formula-level inventory of Appendix B. The exact edition/page/
equation crosswalk must be checked against the complete appendix before a full
coverage claim. Source locations currently identify independently verified route
families and the official metafor documentation. Do not infer coverage from the
list below: each pending item needs its own approved statistical specification.

| Milestone | Scope | Status / completion requirement |
|---|---|---|
| 1 | Means/SDs, pooled Student t, eligible F and exact two-sided p -> d/g | Implemented and tested; normal Wald intervals, LS/J2_LS variance approximations |
| 2 | Full appendix inventory | Preliminary source/candidate inventory prepared; full equation crosswalk awaits Appendix B text (pp. 172-206). Companion coverage is not book coverage. |
| 3 | Other independent continuous routes | First batch complete: arm SE/CI and total-SD reconstruction, disjoint subgroup helper. MD and Glass delta now support arm SD/SE/CI routes. Eligible regression/direct-estimate routes remain pending. |
| 4 | Associations and binary outcomes | Implemented COR/ZCOR, PCOR/ZPCOR, SPCOR/ZSPCOR, OR/RR/RD and PR/PLO/PLN; explicit variance and zero-cell policies. Additional reporting conversions remain pending. |
| 5 | Remaining appendix conversions | Frequency tables, point-biserial/phi routes, approximations and reconstructions; explicit assumptions and uncertainty |
| 6 | Dependent/clustered designs | Paired changes, pre/post controls, ICC/overlap assumptions, named covariance blocks; validate against joint-model/simulation benchmarks |
| 7 | Modern extensions | Implemented IRR, ROM and reported log HR/SE. Reliability and further reporting/design routes remain pending. |
| 8 | Broader mars integration | Reuse validated components while preserving HSMD, network and single-case estimands and published conventions |

For each route, record: target estimand and scale, input/design eligibility,
required quantities and direction, point/variance/covariance formulas, corrections,
source location, method version, worked example, known limitations and tests.
Covariance not identifiable from the inputs must remain unavailable. Neither
automatic statistic selection nor silent assumptions are implemented in milestone 1.

Tests must establish agreement with independent formulas, equivalent reporting
routes, matching-convention reference software, and invariance properties.
Complex later methods also need simulation checks. New methods must not replace
existing mars defaults merely because they use another accepted approximation.

Audit follow-up: point-only MD and display diagnostics fixed; transform_es now
supports analytic scalar and multivariate delta propagation, explicit full
covariance and derivative/domain diagnostics. Semipartial reporting precision
is checked without silently repairing inputs. Variance provenance and inference
cautions are implemented. Alternative interval methods were evaluated in
INFERENCE-EVALUATION.md; they are not substitutes for sampling variances.

Shared-arm covariance batch implemented for MD, OR, RR, RD, ROM and IRR through
compute_es_covariance(). Named matrices flow into transform_es and the existing
explicit-covariance network fitter. See COVARIANCE.md for assumptions and
compatibility checks; joint standardized/correlation methods are now implemented as described below;
partial participant overlap remains pending.

Joint covariance extension: SMD/GLASS use explicit JOINT_DELTA marginals with
normal-summary covariance; PR/PLO/PLN and repeated OR/RR/RD use joint-event
counts; repeated IRR uses supplied aggregate-count covariance; COR/ZCOR use
complete common-sample correlation matrices. Repeated MD/ROM are also supported.
Shared arms and same-participant outcomes/times are covered; partial sample
overlap, adjusted effects and partial/semipartial correlations remain pending.
COVARIANCE.md contains the exact implemented formulas and limitations.
