fit_contrast_model <- function(data, ...) {
  set.seed(42)
  occumb(data = data, ..., n.chains = 1, n.iter = 60, n.burnin = 20,
         n.thin = 1, verbose = FALSE)
}

test_that("predictions and posterior labels retain the fitted contrasts", {
  old_options <- options("contrasts")
  on.exit(options(old_options), add = TRUE)

  train <- occumbData(
    y = array(1L, c(2, 4, 2)),
    spec_cov = list(guild = factor(c("a", "b"))),
    site_cov = list(habitat = c("b", "a", "b", "a"), wet = c(TRUE, FALSE, FALSE, TRUE)),
    repl_cov = list(method = matrix(c("x", "y", "y", "x", "y", "x", "x", "y"), 4))
  )
  newdata <- occumbData(
    y = array(1L, c(2, 1, 1)), spec_cov = train@spec_cov,
    site_cov = list(habitat = "b", wet = TRUE),
    repl_cov = list(method = matrix("x"))
  )

  get_predictions <- function(fit, parameter) {
    list(fitted = predict(fit, parameter = parameter, type = "samples", scale = "link"),
         new = predict(fit, newdata, parameter = parameter, output_dataframe = TRUE))
  }
  get_posterior_outputs <- function(fit, parameter) {
    list(samples = get_post_samples(fit, parameter),
         summary = get_post_summary(fit, parameter),
         samples_df = get_post_samples(fit, parameter, output_dataframe = TRUE),
         summary_df = get_post_summary(fit, parameter, output_dataframe = TRUE))
  }

  parameters <- c("phi", "theta", "psi")
  effects <- c("alpha", "beta", "gamma", "alpha_shared", "beta_shared",
               "gamma_shared", "Mu", "sigma", "rho")
  choices <- c("contr.treatment", "contr.sum")
  for (coding in choices) {
    options(contrasts = c(coding, "contr.poly"))
    fit <- fit_contrast_model(
      train, formula_phi = ~ method, formula_phi_shared = ~ guild,
      formula_theta = ~ wet, formula_theta_shared = ~ method,
      formula_psi = ~ habitat, formula_psi_shared = ~ guild
    )
    expect_identical(fit@occumb_args$contrasts, list(
      phi = list(species = list(method = coding), shared = list(guild = coding)),
      theta = list(species = list(wet = coding), shared = list(method = coding)),
      psi = list(species = list(habitat = coding), shared = list(guild = coding))
    ))
    predictions <- lapply(parameters, get_predictions, fit = fit)
    posterior <- lapply(effects, get_posterior_outputs, fit = fit)
    covariates <- lapply(parameters, get_covariates, occumbFit = fit)

    options(contrasts = c(setdiff(choices, coding), "contr.poly"))
    restored <- unserialize(serialize(fit, NULL))
    for (i in seq_along(parameters)) {
      expect_identical(get_covariates(restored, parameters[i]), covariates[[i]])
      expect_identical(get_predictions(restored, parameters[i]), predictions[[i]])
    }
    for (i in seq_along(effects)) {
      expect_identical(get_posterior_outputs(restored, effects[i]), posterior[[i]],
                       info = effects[i])
    }
  }
})

test_that("factor-specific contrast matrices are preserved", {
  old_options <- options(contrasts = c("contr.treatment", "contr.poly"))
  on.exit(options(old_options), add = TRUE)
  habitat <- factor(c("a", "b", "a", "b"))
  contrasts(habitat) <- matrix(c(2, -2), ncol = 1, dimnames = list(NULL, "custom"))
  train <- occumbData(y = array(1L, c(2, 4, 2)), site_cov = list(habitat = habitat))
  fit <- fit_contrast_model(train, formula_psi = ~ habitat)
  expect_identical(fit@occumb_args$contrasts$psi$species$habitat, contrasts(habitat))

  options(contrasts = c("contr.sum", "contr.poly"))
  newdata <- occumbData(y = array(1L, c(2, 1, 2)), site_cov = list(habitat = factor("b")))
  predicted <- predict(fit, newdata, parameter = "psi", scale = "link", type = "samples")
  gamma <- get_post_samples(fit, "gamma")
  expect_equal(predicted[, , 1], gamma[, , 1] - 2 * gamma[, , 2])
  expect_identical(attr(gamma, "label")$Effects, c("(Intercept)", "habitatcustom"))
})

test_that("fits without a contrasts record continue to use the current option", {
  old_options <- options(contrasts = c("contr.treatment", "contr.poly"))
  on.exit(options(old_options), add = TRUE)
  train <- occumbData(y = array(1L, c(2, 2, 2)), site_cov = list(group = c("a", "b")))
  fit <- fit_contrast_model(train, formula_psi = ~ group)
  fit@occumb_args$contrasts <- NULL
  options(contrasts = c("contr.sum", "contr.poly"))

  gamma <- get_post_samples(fit, "gamma")
  expect_identical(attr(gamma, "label")$Effects, c("(Intercept)", "group1"))
  expected <- gamma[, , 1] - gamma[, , 2]
  fitted <- predict(fit, parameter = "psi", scale = "link", type = "samples")
  expect_equal(fitted[, , 2], expected)
  newdata <- occumbData(y = array(1L, c(2, 1, 2)), site_cov = list(group = "b"))
  predicted <- predict(fit, newdata, parameter = "psi", scale = "link", type = "samples")
  expect_equal(predicted[, , 1], expected)
})

test_that("intercept-only and numeric terms need no contrasts", {
  old_options <- options(contrasts = c("contr.treatment", "contr.poly"))
  on.exit(options(old_options), add = TRUE)
  train <- occumbData(y = array(1L, c(2, 2, 2)), site_cov = list(depth = c(-1, 1)))
  fit <- fit_contrast_model(train, formula_theta_shared = ~ depth, formula_psi = ~ depth)
  empty <- list(species = NULL, shared = NULL)
  expect_identical(fit@occumb_args$contrasts, list(phi = empty, theta = empty, psi = empty))
  parameters <- c("phi", "theta", "psi")
  get_prediction <- function(parameter) predict(fit, parameter = parameter)
  original <- lapply(parameters, get_prediction)
  options(contrasts = c("contr.sum", "contr.poly"))
  expect_identical(lapply(parameters, get_prediction), original)
})
