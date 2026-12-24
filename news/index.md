# Changelog

## serieshaz 0.3.0

- The score and Hessian were wrong for components with parameters below
  about 1e-5, unless the hazard is linear in them. Gompertz components
  with times in hours are the usual case.
  [`fit()`](https://generics.r-lib.org/reference/fit.html) then returned
  meaningless estimates or standard errors. Recompute any such fit.
- A series system ignored the column names (`ob_col` and `delta_col`)
  set in its components. A censoring column with another name was not
  read, so censored units counted as failures. The names now carry over,
  and components with different names are an error. Recompute fits with
  custom components that name a censoring column other than `delta`.
- A unit censored at time 0 stopped the fit with an error when a
  component had no `cum_haz_rate` and an infinite hazard at 0.
- `flexhaz` 0.6.0 is now required, and its corrections also apply to
  series systems: fits no longer depend on the unit of time,
  [`fit()`](https://generics.r-lib.org/reference/fit.html) takes `lower`
  and `upper` instead of ignoring them,
  [`surv()`](https://queelius.github.io/algebraic.dist/reference/surv.html)
  and
  [`cdf()`](https://queelius.github.io/algebraic.dist/reference/cdf.html)
  accept a vector of times, sampling is correct on short time scales,
  and [`mean()`](https://rdrr.io/r/base/mean.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) work. See its NEWS.
  `dist.structure` 0.6.0 is required too.
- The ISBN in the package description belonged to another book.

## serieshaz 0.2.0

CRAN release: 2026-05-23

### New features

- `dfr_dist_series` objects now also inherit from `dist_structure` (from
  the `dist.structure` package). Series-system topology generics work
  out of the box: `phi`, `min_paths`, `min_cuts`, `system_signature`,
  plus the defaults from `dist.structure` (`structural_importance`,
  `reliability`, `dual`, `is_coherent`, `critical_states`,
  `system_lifetime`, `system_censoring`, `birnbaum_importance`,
  `criticality_importance`, `vesely_fussell_importance`,
  `substitute_component`, `compose_systems`).

- The local `ncomponents` and `component` generics are removed and
  re-exported from `dist.structure` instead. This eliminates a latent
  namespace collision when both `serieshaz` and `dist.structure` are
  loaded. Existing user code that calls `ncomponents(sys)` or
  `component(sys, j)` is unaffected.

### Internal

- Class chain on `dfr_dist_series` is now
  `c("dfr_dist_series", "dfr_dist", "dist_structure", "univariate_dist", "dist")`.
  The `"dist_structure"` insertion is positioned after `"dfr_dist"` so
  the optimized `flexhaz` survival, hazard, sampler, and CDF methods
  continue to dispatch first; `"dist_structure"` provides defaults only
  for generics that `flexhaz`/`serieshaz` do not already implement.

## serieshaz 0.1.1

CRAN release: 2026-04-13

### Improvements

- Decomposed system score and Hessian: instead of `numDeriv` on the full
  system log-likelihood, both are computed per-component. When
  components provide analytical `score_fn`/`hess_fn`, the cumulative
  hazard derivatives are extracted analytically (via the all-censored
  trick); the hazard derivatives use
  [`numDeriv::jacobian`](https://rdrr.io/pkg/numDeriv/man/jacobian.html)/[`numDeriv::hessian`](https://rdrr.io/pkg/numDeriv/man/hessian.html)
  per-component (lower-dimensional). The Hessian exploits block
  structure: cross-component blocks reuse rate Jacobians from the score.
  Roughly m-fold speedup for systems with m components.

- Input validation for
  [`component()`](https://rdrr.io/pkg/dist.structure/man/component.html)
  and
  [`component_hazard()`](https://queelius.github.io/serieshaz/reference/component_hazard.md):
  the `j` parameter now rejects non-integer, NA, and vector inputs
  (previously `j = 1.5` silently truncated to `j = 1`).

- [`component_hazard()`](https://queelius.github.io/serieshaz/reference/component_hazard.md)
  closure now reads the system parameter vector lazily, so it reflects
  updates to `sys$par` after construction (e.g., after fitting).

- Guard against zero-parameter components: the constructor now rejects
  `n_par` entries less than 1.

- Aligned `sys_cum_haz` initialization to `numeric(length(t))` for
  explicit vectorization consistency with `sys_rate`.

- Added `numDeriv` to Imports (previously an undeclared transitive
  dependency through `flexhaz`).

- Removed `Remotes` field from DESCRIPTION (CRAN submission blocker).

### Bug Fixes

- Fixed stale parameter capture in
  [`component_hazard()`](https://queelius.github.io/serieshaz/reference/component_hazard.md)
  closure: default parameters were eagerly captured at closure-creation
  time, causing the closure to use outdated values if `sys$par` was
  updated post-construction.

### Tests

- Added tests for left-censored data (`delta = -1`), boundary conditions
  (`t = 0`), `j` parameter validation, `sample_components` error path,
  and decomposed score accuracy.

### Known Limitations

- Exponential series systems are not identifiable from system-level data
  alone (only the sum of rates is identifiable).

## serieshaz 0.1.0

Initial release.

### Features

- [`dfr_dist_series()`](https://queelius.github.io/serieshaz/reference/dfr_dist_series.md)
  constructor composes multiple `dfr_dist` components into a series
  system distribution where the system hazard is the sum of component
  hazards.
- Full inheritance from `dfr_dist`: hazard, survival, CDF, density,
  quantile, sampling, log-likelihood, score, Hessian, and MLE fitting
  all work automatically.
- Analytical cumulative hazard when all components provide
  `cum_haz_rate`; numerical integration fallback otherwise.
- Series-specific introspection:
  [`ncomponents()`](https://rdrr.io/pkg/dist.structure/man/ncomponents.html),
  [`component()`](https://rdrr.io/pkg/dist.structure/man/component.html),
  [`param_layout()`](https://queelius.github.io/serieshaz/reference/param_layout.md),
  [`component_hazard()`](https://queelius.github.io/serieshaz/reference/component_hazard.md),
  [`sample_components()`](https://queelius.github.io/serieshaz/reference/sample_components.md).
- Nested series system support (a `dfr_dist_series` can be a component
  in another series system).
- Four vignettes: overview, mathematical foundations, MLE fitting
  workflows, and advanced composition.
