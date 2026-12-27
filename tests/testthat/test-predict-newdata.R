predict_link_samples <- function(fit, parameter, ...) {
  predict(fit, parameter = parameter, scale = "link", type = "samples", ...)
}

test_that("predict follows the order and number of sites in newdata", {
  set.seed(42)
  train <- occumbData(
    y = array(c(2L, 1L, 3L, 1L, 1L, 2L, 1L, 3L), c(2, 2, 2)),
    site_cov = list(x = c(-1, 1))
  )
  fit <- occumb(formula_psi = ~ x, data = train, n.chains = 1,
                n.iter = 200, n.burnin = 100, n.thin = 1, verbose = FALSE)
  predict_sites <- function(x) {
    newdata <- occumbData(y = array(1L, c(2, length(x), 2)),
                          site_cov = list(x = x))
    predict_link_samples(fit, "psi", newdata = newdata)
  }

  original <- predict_link_samples(fit, "psi")
  swapped <- predict_sites(c(1, -1))
  expect_true(any(original[, , 1] != original[, , 2]))
  expect_identical(dim(swapped), dim(original))
  expect_equal(as.numeric(swapped), as.numeric(original[, , 2:1]))

  gamma <- fit@fit$sims.list$gamma
  for (x in list(5, c(-1, 0, 1))) {
    predicted <- predict_sites(x)
    expect_identical(dim(predicted), c(100L, 2L, length(x)))
    for (j in seq_along(x)) {
      expect_equal(predicted[, , j], gamma[, , 1] + gamma[, , 2] * x[j])
    }
  }
})

test_that("predict uses new covariates for species-specific and shared effects", {
  set.seed(42)
  train <- occumbData(
    y = array(c(2L, 1L, 3L, 1L, 1L, 2L, 1L, 3L), c(2, 2, 2)),
    spec_cov = list(trait = c(-0.5, 0.5)),
    site_cov = list(depth = c(-1, 1)),
    repl_cov = list(temperature = matrix(c(-1, 0.5, 1, -0.5), 2))
  )
  fit <- occumb(
    formula_phi = ~ temperature, formula_phi_shared = ~ trait,
    formula_theta = ~ depth, formula_theta_shared = ~ temperature,
    formula_psi = ~ depth, formula_psi_shared = ~ trait,
    data = train, n.chains = 1, n.iter = 200, n.burnin = 100, n.thin = 1,
    verbose = FALSE
  )
  for (parameter in c("phi", "theta", "psi")) {
    original <- predict_link_samples(fit, parameter)
    expect_identical(predict_link_samples(fit, parameter, newdata = NULL), original)
    expect_identical(predict_link_samples(fit, parameter, newdata = train), original)
  }

  trait <- c(0, 1)
  depth <- c(1, -1)
  temperature <- matrix(c(0, 2, -1, 0.5), 2)
  newdata <- occumbData(
    y = train@y, spec_cov = list(trait = trait), site_cov = list(depth = depth),
    repl_cov = list(temperature = temperature)
  )
  phi <- predict_link_samples(fit, "phi", newdata = newdata)
  theta <- predict_link_samples(fit, "theta", newdata = newdata)
  psi <- predict_link_samples(fit, "psi", newdata = newdata)
  expect_identical(dim(phi), c(100L, 2L, 2L, 2L))
  expect_identical(dim(theta), dim(phi))
  expect_identical(dim(psi), c(100L, 2L, 2L))

  # Calculate each linear predictor directly from the fitted draws.
  draws <- fit@fit$sims.list
  for (i in seq_along(trait)) {
    for (j in seq_along(depth)) {
      expect_equal(psi[, i, j],
                   draws$gamma[, i, 1] + draws$gamma[, i, 2] * depth[j] +
                     draws$gamma_shared * trait[i])
      for (k in seq_len(ncol(temperature))) {
        expect_equal(phi[, i, j, k],
                     draws$alpha[, i, 1] + draws$alpha[, i, 2] * temperature[j, k] +
                       draws$alpha_shared * trait[i])
        expect_equal(theta[, i, j, k],
                     draws$beta[, i, 1] + draws$beta[, i, 2] * depth[j] +
                       draws$beta_shared * temperature[j, k])
      }
    }
  }
})
