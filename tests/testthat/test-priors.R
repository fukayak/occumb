set.seed(45)
data <- occumbData(y = array(1:8, c(2, 2, 2)), spec_cov = list(x = c(-1, 1)))
default_warnings <- capture_warnings(
  default_fit <- occumb(formula_phi_shared = ~ x, data = data, store.data = TRUE,
                        n.chains = 1, n.iter = 40, n.burnin = 10, n.thin = 1, verbose = FALSE)
)

test_that("omitting both prior arguments produces no warnings", {
  expect_length(default_warnings, 0L)
})

test_that("omitting both prior arguments uses weakly informative priors", {
  expect_equal(default_fit@fit$data$prior_prec, 0.25)
  expect_false("prior_ulim" %in% names(default_fit@fit$data))
  expect_identical(default_fit@occumb_args$sigma_prior, "half-normal")
  expect_equal(default_fit@occumb_args$sigma_scale, 1)
  expect_true(all(default_fit@fit$sims.list$sigma > 0))
})

test_that("summary reports the default priors", {
  expect_output(summary(default_fit), "Normal(mean = 0, sd = 2)", fixed = TRUE)
  expect_output(summary(default_fit), "Half-normal(scale = 1)", fixed = TRUE)
})

fit_legacy_jags <- function(...) {
  set.seed(42)
  fit_with_legacy_priors(..., data = occumbData(y = array(1:8, c(2, 2, 2))),
                         store.data = TRUE, n.chains = 1, n.iter = 40,
                         n.burnin = 10, n.thin = 1, verbose = FALSE)
}
legacy_results <- list(
  prec_only = fit_legacy_jags(prior_prec = 1),
  limit_only = fit_legacy_jags(prior_ulim = 2),
  both = fit_legacy_jags(prior_prec = 1e-4, prior_ulim = 2),
  positional = fit_legacy_jags(~ 1, ~ 1, ~ 1, ~ 1, ~ 1, ~ 1, 1, 1e4)
)
legacy_fits <- lapply(legacy_results, `[[`, "fit")

test_that("each legacy argument combination issues one deprecation warning", {
  for (result in legacy_results) {
    expect_length(result$deprecation_warnings, 1L)
    expect_match(result$deprecation_warnings, "prior_prec.*prior_ulim.*deprecated")
  }
})

test_that("explicit prior arguments select the legacy model in JAGS", {
  for (fit in legacy_fits) {
    expect_identical(fit@occumb_args$sigma_prior, "uniform")
    expect_equal(fit@fit$data$prior_prec, fit@occumb_args$prior_prec)
    expect_equal(fit@fit$data$prior_ulim, fit@occumb_args$prior_ulim)
    expect_true(all(fit@fit$sims.list$sigma < fit@occumb_args$prior_ulim))
  }
})

test_that("an omitted legacy argument retains its former default", {
  expect_equal(legacy_fits$prec_only@occumb_args$prior_ulim, 1e4)
  expect_equal(legacy_fits$limit_only@occumb_args$prior_prec, 1e-4)
  expect_identical(legacy_fits$limit_only@fit$samples, legacy_fits$both@fit$samples)
})

test_that("positional prior arguments retain their original meaning", {
  expect_identical(legacy_fits$prec_only@fit$samples, legacy_fits$positional@fit$samples)
})

test_that("summary reports the legacy upper bound", {
  expect_output(summary(legacy_fits$limit_only), "Uniform(0, 2)", fixed = TRUE)
})

test_that("both engines retain the uniform prior for legacy fits", {
  jags <- write_jags_model("i", "i", "i", TRUE, TRUE, TRUE, use_legacy_priors = TRUE)
  nimble <- write_nimble_model("i", "i", "i", TRUE, TRUE, TRUE,
                               1, 1, 1, 1, 1, 1, use_legacy_priors = TRUE)
  for (model in list(jags, nimble)) {
    expect_equal(sum(grepl("sigma[m] ~ dunif(0, prior_ulim)", model, fixed = TRUE)), 1)
    expect_equal(sum(grepl("~ dnorm(0, prior_prec)", model, fixed = TRUE)), 4)
  }
})

test_that("default JAGS priors allow all ten sparse-data runs to finish", {
  skip_on_cran()
  data <- occumbData(y = array(c(1, 0, 3, 0, 0, 0, 0, 2), c(2, 2, 2)))
  for (seed in 1:10) {
    set.seed(seed)
    fit <- occumb(data = data, n.chains = 1, n.iter = 12000, n.burnin = 2000,
                  n.thin = 5, verbose = FALSE)
    expect_equal(nrow(fit@fit$samples[[1]]), 2000, info = paste("seed", seed))
    expect_true(all(is.finite(fit@fit$sims.list$sigma)))
  }
})
