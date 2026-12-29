# Changelog

## occumb (development version)

- Fix a regression in
  [`predict()`](https://rdrr.io/r/stats/predict.html) that caused occumb
  1.2.0 through 1.3.0 to use the fitted covariates even when `newdata`
  was supplied. This could silently produce incorrect predictions or
  cause an error when predicting for more sites or replicates. Recompute
  affected predictions with the existing fit.
- [`predict()`](https://rdrr.io/r/stats/predict.html) now uses the
  training data to evaluate transformations such as
  [`scale()`](https://rdrr.io/r/base/scale.html),
  [`poly()`](https://rdrr.io/r/stats/poly.html), and
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html) on `newdata`.
  Predictions for a site no longer depend on which other sites are
  supplied for these terms.
- [`predict()`](https://rdrr.io/r/stats/predict.html) now accepts
  character and factor covariates in `newdata` with reordered
  observations or a subset of the fitted levels. Factors must preserve
  the relative order of their levels.
  [`predict()`](https://rdrr.io/r/stats/predict.html) restores the full
  set of training levels for factors before evaluating terms such as
  `as.integer(h)` and `relevel(h, ref = "b")`. Terms that convert
  character covariates, such as `as.integer(factor(h))` and
  `C(h, "contr.sum")`, are also evaluated using all the training levels.
- [`predict()`](https://rdrr.io/r/stats/predict.html) now restores
  contrasts specified in the formula with terms such as
  `C(h, "contr.sum")` without reporting that they were dropped. It also
  returns predictions with a warning when
  [`splines::bs()`](https://rdrr.io/r/splines/bs.html) extrapolates
  beyond the boundary knots.
- [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
  now saves the contrasts used for each model matrix. Changing the R
  contrasts option after fitting no longer affects predictions from
  [`predict()`](https://rdrr.io/r/stats/predict.html) or effect labels
  in
  [`get_post_samples()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
  and
  [`get_post_summary()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md).
  - Earlier versions did not save the contrasts. Before using a model
    fitted with an earlier version, restore the
    `options(contrasts = ...)` setting used when fitting it.
- [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) now stop if a
  model formula produces missing or infinite values or a model matrix
  with the wrong number of rows. Earlier versions could silently drop
  rows and assign covariate values to the wrong observations.
  - If the problem affected the training data, correct the formula or
    data and refit the model.
    [`get_post_samples()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
    and
    [`get_post_summary()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
    also stop if they detect this problem in an existing fit. If only
    `newdata` was affected, correct it and repeat the prediction with
    the existing fit.
- Fix an error that could stop
  [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
  with JAGS 5 (“Non positive definite matrix in call to logdet”). The
  multivariate normal distribution of species-specific effects in the
  JAGS model is now expressed as an equivalent product of univariate
  conditional normal distributions. The model and prior distributions
  for the JAGS engine are unchanged.
- Change the default priors in
  [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md).
  Refitting the same data can change posterior estimates. Community
  means and shared effects now have normal priors with mean 0 and
  standard deviation 2. Between-species standard deviations have
  half-normal priors with scale 1. Consider centering and scaling
  continuous covariates before creating the data object. With these
  priors NIMBLE uses a slice sampler for each `sigma` and retains the
  Barker sampler for `Mu`.
  - Deprecate `prior_prec` and `prior_ulim`. Explicitly supplying either
    argument still selects the legacy priors and issues a warning. Use
    `prior_prec = 1e-4, prior_ulim = 1e4` to reproduce the former
    defaults. Both arguments will be removed in a future release.
- Fix a bug in the NIMBLE model where invalid (i.e., non-positive
  definite) correlation matrices of species-specific effects were not
  rejected and could be included in the posterior samples. Results
  obtained with `engine = "NIMBLE"` in occumb 1.3.0 may be affected, not
  only for `rho` but also for other parameters such as `sigma`;
  refitting is recommended. Both the JAGS and NIMBLE engines now specify
  an LKJ(1) prior distribution for the correlation matrix.
- Integrate out the latent gamma variables in both the JAGS and NIMBLE
  observation models using a Dirichlet-multinomial likelihood. Draw `pi`
  from its conditional posterior for each saved MCMC sample.
  - Add shared helpers for marginalizing r and reconstructing pi.
  - Fix failures when reconstructing `pi` after MCMC with very small or
    large `phi` values in either engine. If any saved `phi` values round
    to zero or infinity,
    [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
    retains the draws and warns that posterior summaries of `phi` may be
    unreliable.
  - Keep `gof(fit, stats = "deviance")` available for both engines using
    the saved `pi` draws. Replicates with zero total reads contribute
    zero to all three goodness-of-fit statistics, including when no
    species were captured.
- Change
  [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
  defaults to `n.burnin = 5000` and `n.iter = 15000` (previously `10000`
  and `20000`, respectively). Marginalizing the latent gamma variables
  allows a shorter burn-in for both engines while keeping 10,000
  iterations per chain after burn-in.
- Clarify in the documentation that updating models fitted with
  [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
  via the [`update()`](https://rdrr.io/r/stats/update.html) method
  provided by `jagsUI` is not supported.
- Discontinue DIC for new JAGS fits. `DIC = TRUE` issues a warning and
  is ignored.
- Fix a bug in the effect labels in
  `get_post_summary(fit, "rho", output_dataframe = TRUE)` for NIMBLE
  fits with four or more species-specific effects. New NIMBLE fits also
  list the correlations in the same order as JAGS.
- Updated help documents and vignettes.

### occumb 1.3.0 (2026-04-04)

- Add an option to select the NIMBLE engine in
  [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
  (thanks to `hoxo-m`).
- Add a vignette comparing the performance of the JAGS and NIMBLE
  engines.
- Fix a bug in
  [`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md)
  and
  [`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
  that could cause erroneous errors when species detection probabilities
  are low.
- Some internal changes for package testing.

### occumb 1.2.2 (2026/1/9)

- This patch release includes internal changes for the anticipated JAGS
  5.0.0 release (thanks to `martynplummer`) and fixes for math rendering
  issues in the package vignettes.

### occumb 1.2.1 (2025/7/16)

- This patch release only fixes bibliographic information in package
  documents.

### occumb 1.2.0 (2025/5/23)

- Add a data frame input option in
  [`occumbData()`](https://fukayak.github.io/occumb/dev/reference/occumbData.md).
- Add a data frame output option in
  [`get_post_samples()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
  and
  [`get_post_summary()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md).
- Add a data frame output option in
  [`predict()`](https://rdrr.io/r/stats/predict.html).
- Add `stats = chi_squared` option to
  [`gof()`](https://fukayak.github.io/occumb/dev/reference/gof.md).
- Internal changes to fix a number of known bugs, more helpful error
  messages, and additional testing.
- Improved function documentation.

### occumb 1.1.0 (2024/3/26)

- Add [`predict()`](https://rdrr.io/r/stats/predict.html) method for
  `occumbFit` class.
- Fix [`summary()`](https://rdrr.io/r/base/summary.html) method for
  `occumbFit`: no longer outputs comments on convergence and DIC.
- Internal changes to fix a number of known bugs, more helpful messages,
  and additional testing.
- Improved function documentation and vignette.

### occumb 1.0.3 (2024/01/04)

- Internal changes to fix a number of known bugs, more helpful error
  messages, and additional testing.
- Improved function documentation.

### occumb 1.0.2 (2023/10/19)

- Fix license issue: occumb is licensed under GPLv3.
- Some document fixes.

### occumb 1.0.1 (2023/09/21)

- This patch release fixes issues with
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods not being
  exported correctly.
- It also improves
  [`gof()`](https://fukayak.github.io/occumb/dev/reference/gof.md) to
  accept additional arguments for figure formatting.

### occumb 1.0.0 (2023/09/14)

- Add `z`, `theta`, and `phi` arguments to
  [`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md).
- Add `psi`, `theta`, and `phi` arguments to
  [`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md).
- Fix
  [`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
  to account for site-heterogeneity of parameters.
- Remove `loglik()` function from the package.
- Some bug fixes, internal changes, and document improvements.

### occumb 0.6.1 (2023/07/27)

- Add model specification vignette.
- Some fixes and improvements of documentation.

### occumb 0.6.0 (2023/07/20)

- Add package vignette.
- Add `fish` and `fish_raw` data.
- Add `occumbGof` class.
- Add and fix methods for `occumbData`, `occumbFit`, and `occumbGof`
  classes.
- Change defaults for `cores` arguments for
  [`gof()`](https://fukayak.github.io/occumb/dev/reference/gof.md),
  [`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md),
  and
  [`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
  functions.
- Some bug fixes, internal changes, and documentation improvements.

### occumb 0.5.1 (2023/04/27)

- Add pkgdown website.
- Some bug fixes and internal changes.

### occumb 0.5.0 (2023/04/26)

- Add
  [`get_post_samples()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
  and
  [`get_post_summary()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
  functions.
- Add option for parallel computation in
  [`gof()`](https://fukayak.github.io/occumb/dev/reference/gof.md)
  function.
- Fix some bugs in
  [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
  functions.
- Fix an issue of parallel computation of
  [`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md)
  and
  [`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
  functions on Windows.

### occumb 0.4.2 (2022/12/13)

- Fix an issue of parallel computation of
  [`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md)
  and
  [`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
  functions on Windows.

### occumb 0.4.1 (2022/11/16)

- Fix some computational issues in
  [`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md)
  and
  [`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
  functions.

### occumb 0.4.0 (2022/06/03)

- Add
  [`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md)
  and
  [`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
  functions.
- Add
  [`list_cond_L()`](https://fukayak.github.io/occumb/dev/reference/list_cond_L.md)
  and
  [`list_cond_R()`](https://fukayak.github.io/occumb/dev/reference/list_cond_R.md)
  functions.

### occumb 0.3.0 (2022/03/31)

- Add [`gof()`](https://fukayak.github.io/occumb/dev/reference/gof.md)
  function.
- Add `loglik()` function.
- Add `...` argument to
  [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
  function.
- Add `data` field in `occumbFit` class.

### occumb 0.2.1 (2021/11/21)

- A few bug fixes.
- Add validations for the inputs of
  [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md).

### occumb 0.2.0 (2021/11/19)

- Change occumbData class specification and
  [`occumbData()`](https://fukayak.github.io/occumb/dev/reference/occumbData.md)
  function.
- Add
  [`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
  function.
- Add methods for `occumbFit` class: `plot`, `print`, `summary`.

### occumb 0.1.0 (2021/9/10)

- Initial development of occumb package.
- Add
  [`occumbData()`](https://fukayak.github.io/occumb/dev/reference/occumbData.md)
  function.
