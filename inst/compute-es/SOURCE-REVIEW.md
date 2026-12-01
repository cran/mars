# Effect-size source review

Review date: 2026-09-13. The initial review established specifications. The SE, total-SD and subgroup
reconstruction batch has since been implemented. MD and GLASS now support arm
SD/SE/CI summaries; CONTINUOUS-MEASURES.md records their reviewed conventions.
The book crosswalk is still pending.

## Evidence and limits

The [scanned contents](https://external.dandelon.com/download/attachments/dandelon/ids/CH001B0EF4AE53E10DC07C1258052004778D0.pdf)
locate 18 leaf subsections of Appendix B. They do not expose the equations.
The intended reference is Lipsey and Wilson (2001); the printing must be verified
against a complete source. The contents locate the appendix beginning at printed
page 172 and the following appendix at 207.

[Wilson's companion equations](https://www.campbellcollaboration.org/calculator/equations)
(version 2023.11.27) contain 47 numbered entries. The companion is a separate,
later resource and cannot establish equation-by-equation coverage of the book.
The JSON inventory distinguishes topic mapping from verified formula equivalence.
Required-input lists and mathematical classifications are proposed mars design
requirements, not claims that every source supplies those inputs or assumptions.

All 47 companion entries have an inventory record. Nine entries now map to
implemented compute_es routes, and one entry maps to aggregate_es_subgroups().
The other 37 entries remain pending. Binary-count ratios and reported Pearson
correlations were implemented using independent reference formulas; their book
equation equivalence remains unverified. Other implemented families and the
means_ci extension are tracked separately from companion section coverage.
See FAMILIES.md for correlation, binary, proportion and ratio specifications.
Several book topics have no established companion match; empty mappings preserve
those gaps.

## Displayed equations requiring independent review

The following concerns refer to the displayed companion text, **not** to verified
book errata or tested behavior of the calculator's executable code.

| Companion section | Concern | Independent check required |
|---|---|---|
| 1.1 | The displayed g standard-error expression refers back to an SE under the square root. | Standard error must equal the square root of variance. Existing mars computation follows that identity. |
| 1.12 | The balanced-group expression is inconsistent with the general expression if N denotes total sample size. | Use F=t^2 and the pooled t-to-d identity, retaining direction. |
| 1.7 | The displayed change-SD reconstruction is dimensionally inconsistent if its input denotes an SD. | Derive from Var(post-pre), state equal-SD assumptions, and verify against a separate reference. |
| 1.13 | The displayed between-group expression does not reduce to zero when all means coincide. | Recover the within-group mean square through the ordinary ANOVA sums-of-squares identity. |

For example, with n1=n2=20 and t=2, F=4 and d=t*sqrt(1/20+1/20)
=0.6324555. The same answer follows from 2*sqrt(F/(n1+n2)). A balanced
shortcut must reproduce it. The current compute_es F route already does.

Under equal pre/post SDs s and correlation r, Var(post-pre)=2*s^2*(1-r),
so s=SD_change/sqrt(2*(1-r)). Without the equal-SD restriction, one change SD
and a correlation generally cannot recover both component SDs.

For disjoint groups, grand_mean=sum(n_j*m_j)/sum(n_j) and
SS_between=sum(n_j*(m_j-grand_mean)^2). Equal group means imply zero
SS_between. When an eligible nonzero omnibus F is available, the residual
mean square follows from (SS_between/(k-1))/F. Its denominator degrees of
freedom belong to the full fitted design, not necessarily a selected pair.

These identities are independent algebraic checks, not a license to deploy the
complex routes without a matching variance derivation and benchmark example.

## Release gates

- Obtain Appendix B and identify the exact edition/printing, equation labels,
  assumptions, examples and any documented corrections.
- Replace provisional topic links with checked formula-level links. Do not
  reuse companion section numbers as book equation numbers.
- For every proposed route, specify both the estimand and its uncertainty.
  Point estimation and variance availability may have different prerequisites.
- Verify source conflicts against another primary methodological reference and
  a numerical example before enabling affected routes.
- Retain the current correction/variance options. Companion-style approximate
  g with J-squared-scaled variance is not identical to the current default exact
  correction with LS variance.

The absence of the complete appendix blocks the claim of a complete book
crosswalk; it does not block independently sourced, explicitly scoped additions.
