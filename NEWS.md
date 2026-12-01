# mars 0.6.1

Since the [CRAN release of mars 0.2.2](https://CRAN.R-project.org/package=mars),
`mars` has expanded from univariate and multivariate meta-analysis to cover
more study designs and more of the evidence synthesis workflow.

- **Meta-analysis and meta-regression.** Fit multilevel, repeated-effects, and
  location-scale models. Use LASSO or exploratory random forests to screen
  moderators, and `masmr()` to assess substantive associations while accounting
  for methodological differences and testing sensitivity to those assumptions.
- **Network meta-analysis.** Combine direct and indirect treatment evidence,
  including multi-arm trials and repeated outcomes. Compare treatments with
  league tables, rankings, and prediction intervals, and assess agreement
  between direct and indirect evidence with node-splitting and design diagnostics.
- **Diagnostic test accuracy.** Jointly pool sensitivity and specificity for
  individual tests, paired tests, or multiple thresholds. Supported count-based
  models account for within-study dependence, and summary ROC curves show how
  sensitivity and specificity trade off.
- **Effect sizes and dependent data.** Compute and transform effect sizes for
  continuous, binary, and correlation data, and compute single-case measures.
  Construct sampling covariance matrices for supported effects that share
  study arms or participants.
- **Inference and sensitivity analysis.** Use cluster-robust, Hartung–Knapp,
  or Satterthwaite inference where supported. Assess study influence and
  publication bias with diagnostics and selection models. Complete eligible
  missing continuous moderators with EM.
- **Resampling and permutation tests.** Use study-level bootstrap intervals and
  leave-one-study-out jackknife diagnostics for supported standard and network
  meta-analyses. Independent univariate models also support sign-flip tests and
  permutation tests of moderators.
- **Correlation synthesis and reporting.** Pool mixed correlations and use the
  pooled estimates in path, exploratory factor, or confirmatory factor analysis.
  New reporting tools include Markdown, HTML, and Word exports, forest plots,
  PRISMA diagrams, risk-of-bias plots, and evidence gap maps.

## Updating existing code

- Use named arguments in `mars()` calls because new arguments were inserted
  into its call signature.
- Replace `OS()` with `olkin_siotani()`. The path helpers `find_reg_coef()`,
  `find_B()`, `Mul_R2()`, and `c_mat_ft()` are deprecated. Use `model_fit()` for
  a single correlation matrix or `path_model()` for a fitted correlation synthesis.
