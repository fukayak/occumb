test_that("occumb rejects missing values produced by a formula before fitting", {
  data <- occumbData(
    y = array(1L, c(2, 4, 2)),
    site_cov = list(x = c(1, 0, 3, 4), z = c(1, 0, 1, 1))
  )
  expect_error(
    occumb(data = data, formula_psi = ~ I(x / z), n.chains = 1, n.iter = 60,
           n.burnin = 20, n.thin = 1, verbose = FALSE),
    "formula_psi.*missing"
  )
})

test_that("predict rejects missing rows regardless of the global na.action", {
  make_sites <- function(x) {
    occumbData(y = array(1L, c(2, length(x), 2)), site_cov = list(x = x))
  }
  train <- make_sites(c(5, 15, 25, 5))
  newdata <- make_sites(c(5, 40, 25, 15))
  set.seed(42)
  fit <- occumb(data = train, formula_psi = ~ cut(x, c(0, 10, 20, 30)),
                formula_theta_shared = ~ log(x), n.chains = 1, n.iter = 60,
                n.burnin = 20, n.thin = 1, verbose = FALSE)

  old_options <- options("na.action")
  on.exit(options(old_options), add = TRUE)
  for (action in c("na.omit", "na.exclude", "na.pass", "na.fail")) {
    options(na.action = action)
    expect_error(predict(fit, newdata, parameter = "psi", type = "samples"),
                 "formula_psi.*newdata.*missing")
  }
  expect_error(predict(fit, make_sites(40), parameter = "psi"),
               "formula_psi.*newdata.*missing")
  expect_error(predict(fit, make_sites(0), parameter = "theta"),
               "formula_theta_shared.*newdata.*non-finite")

  # Simulate a fit made before missing rows were rejected.
  fit@occumb_args$contrasts <- NULL
  fit@data <- newdata
  expect_error(predict(fit, train, parameter = "psi"), "formula_psi.*refit")
  expect_error(get_post_samples(fit, "gamma"), "formula_psi.*refit")
  expect_error(get_post_summary(fit, "gamma"), "formula_psi.*refit")
})

test_that("model matrices must have one row per covariate observation", {
  data <- occumbData(
    y = array(1L, c(2, 4, 2)), site_cov = list(x = 1:4),
    repl_cov = list(v = matrix(1:8, 4))
  )
  expect_error(set_covariates(data, ~ diff(x), ~ 1, "psi"),
               "formula_psi.*expected 4 rows.*got 3")
  expect_error(set_covariates(data, ~ 1, ~ diff(v), "theta"),
               "formula_theta_shared.*expected 16 rows.*got 15")
  expect_error(set_covariates(data, ~ I(c(v, v)), ~ 1, "phi"),
               "formula_phi.*expected 8 rows.*got 16")
})

test_that("non-finite values from transformations and interactions are rejected", {
  data <- occumbData(
    y = array(1L, c(2, 2, 2)),
    site_cov = list(x = c(0, 1e200), z = c(1, 1e200)),
    repl_cov = list(v = matrix(c(1, 2, 0, 4), 2))
  )
  expect_error(set_covariates(data, ~ I(1 / v), ~ 1, "phi"),
               "formula_phi.*non-finite")
  expect_error(set_covariates(data, ~ 1, ~ log(x), "theta"),
               "formula_theta_shared.*non-finite")
  expect_error(set_covariates(data, ~ x:z, ~ 1, "psi"),
               "formula_psi.*non-finite")
})

test_that("warnings during training and contrast application remain errors", {
  data <- occumbData(y = array(1L, c(2, 6, 2)),
                     site_cov = list(depth = 1:6, habitat = rep(c("a", "b", "c"), 2)))
  expect_error(set_covariates(data, ~ poly(habitat, 2), ~ 1, "psi"),
               "Numerical operations on character covariates 'habitat'")
  expect_error(set_covariates(data, ~ splines::bs(depth, Boundary.knots = c(1, 5)),
                              ~ 1, "psi"))

  mismatched <- list(species = list(missing_term = "contr.sum"))
  expect_error(set_covariates(data, ~ habitat, ~ 1, "psi", training_data = data,
                              saved_contrasts = mismatched), "missing_term")
})

test_that("all unused saved contrasts are reported even when some match", {
  frame <- model.frame(~ habitat, data = data.frame(habitat = c("a", "b")))
  saved_contrasts <- list(habitat = "contr.sum", season = "contr.sum", site = "contr.sum")
  expect_error(build_model_matrix(terms(frame), frame, saved_contrasts),
               "absent from the model frame: season, site")
})
