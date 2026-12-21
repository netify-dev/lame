# lame 1.4.5

* The zero and the unit of the data no longer enter a fit: a response far from zero, a year, a logged size or a covariate in dollars gives the same fit on every route, with the coefficients written for the data as given. Normal and count fits, fits with covariates far from zero and fits with slopes by actor change; `ame()` no longer stops on covariates of very different scales and the fast routes no longer refuse large ones.
* Missing ties: the coefficient prior is built from the cells that hold a tie, a tie whose covariate is missing is fitted at the covariate's average, and a fast fit averages a node covariate over an actor's observed ties, and a period without an observed tie adds nothing to a fit. Fits with missing ties change.
* Networks, covariates and `newdata` are matched by name when named and by position otherwise, in the fits, in `lame_multi()` and in the helpers (`list_to_array()`, `nodefactor()`, `as_lame_y()`, `el2sm()`, `evaluate_heldout()`).
* Every fit carries one record of its model, data, chains and files (`fit$record`): only chains of one model on the same data are pooled or continued, and `lame_resume()` continues a run ended by an interrupt or a time limit.
* `fitted()`, `predict()`, `residuals()`, `simulate()`, `coef()`, `confint()`, `tidy()` and `summary()` agree on every route and pool all chains; `plot()` of a fit draws the trace, fit, effects and position figures, one page each.
* Repairs: a fast fit that keeps fewer latent factors than asked for is the fit of the rank it keeps (count fits had fitted means far too large) and a higher rank never returns fewer factors, on the dynamic fast route too, whose static factors no longer end at a zero product the sampler does not find; sampler fits with blocks of unobserved dyads, rank-one moving positions, very dispersed counts, ordinal panels with an empty period, and verbose runs without burn-in; ordinal fits with explicit cutpoints have an intercept by default, ordinal forecasts are expected categories, and an argument value taken from a named vector or abbreviated is read as the value it names.
* Retired: `lame_robust()`, `ame_memory_usage()`, `ame_memory_settings()`, `array_to_list()`, `per_actor_slopes()`, `als_dynamic_beta()`, `posterior_quantiles()`, `simulate_posterior()`, `prediction_draws_long()`, `rhat_dynamic_beta()` and `sampler_describe()`; internal helpers such as `design_array()` are no longer exported, and every stop carries the class `lame_error`.

# lame 1.4.4

* Actors with no observed tie are dropped before fitting and listed in `fit$dropped_actors`.
* Panels with one-sided actors, absent actors or empty periods fit without stalling.
* `dynamic_rho = TRUE` estimates an error variance for each period.
* Poisson fits on sparse counts settle faster, and counts above the 32-bit integer range are accepted.
* `uv_plot()` draws each actor of a symmetric fit once.

# lame 1.4.3

* Performance improvements to the sampling loops.
* Families `cbin` and `frn` are no longer supported.
* `lame()` no longer takes `als_multistart`; use `multistart`.
* Latent positions of bipartite fits now use the whole posterior instead of a
  single draw, and their SDs are fixed (they were far too large for static
  fits).
* Fast binary fits (`ame_als()`, `lame_als()`) at rank above 0 keep a
  multiplicative term they used to lose without notice. A fit that keeps fewer
  dimensions than requested now says so with a warning.
* Fast fits that used to stop (not converged, separated covariate, extreme
  response scale) now return a fit with a warning, and are much faster on
  bipartite data.
* Fast fits with moving effects or positions report persistence and scale as estimates only when the data carry enough signal to determine them.
* The sampler's prior on the dyadic correlation is flat. A chain that has not
  settled after its extensions is returned with a warning instead of an error.
* Symmetric models use a node covariate once, whether it is passed as `Xrow`
  or `Xcol`.
* `uv_plot()` can show more than two dimensions and handles large bipartite
  networks.

# lame 1.4.2

* Fast fits (`ame_als()`, `lame_als()`, `method = "als"`) now give a standard
  error for every estimate.
* Fast fits on very sparse or very dense binary networks warn that the sampler
  is more accurate there.
* Removed options that were no longer supported, including `bias_correct`,
  `non_normal_method`, `dynamic_G` and the old `print` argument.
* Dynamic latent positions in `lame()` mix better and a few default priors
  changed.
* Smaller fixes to fitted values, bipartite output and messages.

# lame 1.4.1

* Latent positions of `lame()` fits with `dynamic_uv = TRUE` are fixed. They
  were averages of draws that differ by a rotation, which shrank them toward
  zero; they now factor each period's posterior mean product, and their
  posterior SDs come from the saved draws. `latent_positions()`, `uv_plot()`
  and `simulate(type = "approximate")` use them, also on fits saved with 1.4.0.
* Fits stopped early by `max_seconds` trim every set of saved draws.
* Smaller fixes to messages, `ame_memory_settings()` and frn starting values.

# lame 1.4.0

Many fixes change estimates, so refit models saved with 1.3.x.

## Breaking changes

* `ame()` and `lame()` run two chains by default and compare them before
  returning; a fit whose chains have not settled is extended and then refused
  with a classed error. `chains = 1` runs one chain.
* `dynamic_ab = TRUE` models each actor's effect as a level plus an AR(1)
  deviation, so `va`, `vb`, `rho_ab` and `sigma_ab` are not comparable with
  1.3.x.
* Fits with latent factors report the identified split between the latent
  product and the additive terms; the linear predictor is unchanged.
* New default priors, including a `1 - rho^2` prior on the dyadic correlation.
* ALS fits are empirical-Bayes by default for normal, binary and Poisson
  outcomes (`bias_correct`).
* Unsupported inputs and combinations stop with classed errors, among them
  `dynamic_G = TRUE`, snap ALS, collinear designs and non-integer Poisson
  outcomes.
* Installation needs a C++17 compiler.

## New features

* `lame_robust()` for continuous panels with heavy-tailed residuals.
* `lame(sampler = "tempered")` for symmetric binary panels.
* `predict(interval = "prediction")` for `lame` fits.
* `lame_resume()` continues a fit or checkpoint from its saved sampler state.
* `trace_plot()` shows the dynamic hyperparameters.

## Improvements

* Faster mixing across families and network modes, with the costly sampler
  steps in compiled code; static ALS fits are much faster.
* Print and summary output goes to standard output; plots are restyled.

## Bug fixes

* Many fixes to posterior calculations, prediction, simulation and reporting,
  including bipartite dynamic latent positions, Poisson fitted values,
  Pearson residuals and `simulate()` with `newdata`.

# lame 1.3.4
* The handful of Gibbs samplers and helpers once adapted from `amen` have been
  rewritten from the underlying published methods, so the package carries no
  derived code and stays under the MIT license.
* Fixed a prior-scaling bug that could silently collapse the latent factors in
  asymmetric `ame()` fits with `R > 0`; fits now match `amen`.
* `dynamic_ab` fits carry per-period posterior SDs, so
  `ab_plot(fit, plot_type = "ribbon")` draws a real credible band.
* A few documented options now do what they say: `log_lik_method = "augmented"`,
  `gof(nsim = NULL)` (uses all draws), and bootstrap error bars in `ab_plot()`
  for `ame_als` fits. Dropped an unused argument and fixed some stale help text.
* Fitting no longer leaves a `.Random.seed` behind or touches `options(warn)`.
* Fixed Rd markup flagged by CRAN.
* Time-varying coefficients (`dynamic_beta`) compose freely with the
  multiplicative latent factors (`R > 0`) and additive sender/receiver effects,
  for every family and network type. Coefficients can follow AR(1),
  random-walk, or Matern dynamics, and `predict()` carries that drift into its
  forecasts.
* `netify` objects can be passed straight to `ame()`, `lame()`, and the ALS
  fitters; a network's `symmetric` attribute is honored automatically, and
  named covariates are aligned to `Y` by actor.
* Set `posterior_opts = list(save_UV = TRUE)` to keep the per-draw latent
  factors (and the bipartite mixing matrix), so `latent_positions()`,
  `uv_plot()`, and the goodness-of-fit tools report posterior uncertainty
  directly. Symmetric fits now store `V_samples` (`U L` per draw) alongside
  `U_samples`, so the per-draw latent similarity `U L U'` is reconstructable
  via `simulate_posterior(fit, "UV")`.
* `summary()` on a `lame` fit exposes the coefficient table under
  `$coefficients`, matching `summary.ame` and the `broom`/`lm` idiom.
## Known limitations
* Bipartite `fit$U` / `fit$V` are a single posterior draw (the rotation is
  unidentified); use `fit$YPM` or `reconstruct_UVPM()` for the stable
  multiplicative structure.
* In the bipartite `dynamic_uv` path, latent persistence `rho_uv` is only
  weakly identified -- read it qualitatively. The unipartite path is unaffected.
# lame 1.2.0
* Cleaned up ALS support and documentation.
* Raised the `lame(method = "als")` iteration cap and exposed dynamic ALS
  convergence component traces.
* Stabilized dynamic-UV MCMC by normalizing the raw `U`/`V` coordinate scale,
  centering additive row/column effects, pooling very sparse additive effects
  toward the prior mean, and carrying ALS fits into MCMC with `als_start_vals()`.
# lame 1.1.0
## New features
* Fast, MCMC-free estimation via `ame_als()` and `lame_als()`: an alternating
  least squares / IRLS point estimator for the normal, binary, and Poisson
  families. Supports parametric-bootstrap and sandwich standard errors and the
  full S3 method set (`coef()`, `vcov()`, `confint()`, `predict()`, `tidy()`,
  `glance()`, and the diagnostic plots).
# lame 1.0.0
## Initial CRAN Submission
### Features
* Cross-sectional network analysis via `ame()` with support for 6 distributional
  families: normal, binary, ordinal, Poisson, censored binary, and fixed rank
  nomination.
* Longitudinal network analysis via `lame()` with dynamic additive and
  multiplicative effects modeled as AR(1) processes.
* Support for both unipartite (square) and bipartite (rectangular) network
  structures.
* Covariate support: dyadic (`Xdyad`), row (`Xrow`), and column (`Xcol`)
  covariates with automatic design matrix construction.
* S3 methods: `print()`, `summary()`, `coef()`, `vcov()`, `confint()`,
  `predict()`, `fitted()`, `residuals()`, `simulate()`, `plot()`.
* Visualization functions: `trace_plot()`, `gof_plot()`, `ab_plot()`,
  `uv_plot()` for MCMC diagnostics and model assessment.
* Goodness-of-fit via posterior predictive checks with `gof()`.
* C++ acceleration via Rcpp and RcppArmadillo for core sampling routines.
* Handles changing actor compositions across time periods.
