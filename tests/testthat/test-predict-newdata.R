predict_link_samples <- function(fit, parameter, ...) {
  predict(fit, parameter = parameter, scale = "link", type = "samples", ...)
}

fit_prediction_model <- function(data, ...) {
  set.seed(42)
  occumb(data = data, ..., n.chains = 1, n.iter = 60, n.burnin = 20,
         n.thin = 1, verbose = FALSE)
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

test_that("predict evaluates transformed terms using the training sites", {
  make_sites <- function(depth) {
    occumbData(y = array(1L, c(2, length(depth), 2)),
               site_cov = list(depth = depth))
  }
  depth <- c(10, 20, 30, 40)
  train <- make_sites(depth)
  for (formula in list(~ scale(depth), ~ poly(depth, 2), ~ splines::ns(depth, df = 2))) {
    fit <- fit_prediction_model(train, formula_psi = formula)
    original <- predict_link_samples(fit, "psi")
    expect_equal(predict_link_samples(fit, "psi", newdata = train), original)
    for (sites in list(4:1, 3:4, 2L)) {
      predicted <- predict_link_samples(fit, "psi", newdata = make_sites(depth[sites]))
      expect_identical(dim(predicted), c(40L, 2L, length(sites)))
      expect_equal(as.numeric(predicted), as.numeric(original[, , sites]))
    }
    added <- predict_link_samples(fit, "psi", newdata = make_sites(c(depth, 100)))
    expect_equal(as.numeric(added[, , 1:4]), as.numeric(original))
  }
})

test_that("predict preserves spline extrapolation warnings and uses the fitted basis", {
  make_sites <- function(depth, habitat) {
    occumbData(y = array(1L, c(2, length(depth), 2)),
               site_cov = list(depth = depth, habitat = factor(habitat)))
  }
  depth <- 1:6
  train <- make_sites(depth, rep(c("a", "b"), 3))
  new_depth <- c(0L, 4L, 7L)
  newdata <- make_sites(new_depth, rep("b", 3))
  basis <- splines::bs(depth, df = 4)
  expected_warnings <- capture_warnings(new_basis <- stats::predict(basis, new_depth))
  expect_length(expected_warnings, 1L)

  for (with_contrasts in c(FALSE, TRUE)) {
    formula <- if (with_contrasts) {
      ~ splines::bs(depth, df = 4) + C(habitat, "contr.sum")
    } else {
      ~ splines::bs(depth, df = 4)
    }
    fit <- fit_prediction_model(train, formula_psi = formula)
    expect_no_warning(in_range <- predict_link_samples(fit, "psi", newdata = train))
    expect_equal(in_range, predict_link_samples(fit, "psi"))

    warnings <- capture_warnings(predicted <- predict_link_samples(fit, "psi", newdata = newdata))
    expect_identical(warnings, expected_warnings)
    design <- cbind(1, new_basis)
    if (with_contrasts) design <- cbind(design, -1) # Level b under contr.sum
    gamma <- fit@fit$sims.list$gamma
    for (i in 1:2) {
      expect_equal(predicted[, i, ], unname(gamma[, i, ] %*% t(design)))
    }
  }
})

test_that("predict scales replicate covariates on the fitted rows for each effect", {
  temperature <- matrix(c(10, 20, 30, 40), 2)
  train <- occumbData(y = array(1L, c(2, 2, 2)),
                      repl_cov = list(temperature = temperature))
  fit <- fit_prediction_model(train, formula_phi = ~ scale(temperature),
                              formula_theta_shared = ~ scale(temperature))
  newdata <- occumbData(y = array(1L, c(2, 1, 1)),
                        repl_cov = list(temperature = matrix(50)))
  phi <- predict_link_samples(fit, "phi", newdata = newdata)
  theta <- predict_link_samples(fit, "theta", newdata = newdata)

  # Shared effects have one row per species, site and replicate.
  draws <- fit@fit$sims.list
  scaled <- (50 - mean(temperature)) / sd(c(temperature))
  scaled_shared <- (50 - mean(temperature)) / sd(rep(temperature, each = 2))
  for (i in 1:2) {
    expect_equal(phi[, i, 1, 1], draws$alpha[, i, 1] + draws$alpha[, i, 2] * scaled)
    expect_equal(theta[, i, 1, 1], draws$beta[, i, 1] + draws$beta_shared * scaled_shared)
  }
})

test_that("predict retains training levels in shared interactions", {
  make_sites <- function(depth, habitat) {
    occumbData(y = array(1L, c(2, length(depth), 2)),
               site_cov = list(depth = depth, habitat = habitat))
  }
  depth <- c(10, 20, 30, 40)
  habitat <- c("b", "a", "b", "a")
  train <- make_sites(depth, habitat)
  fit <- fit_prediction_model(train, formula_psi_shared = ~ scale(depth) * habitat)
  original <- predict_link_samples(fit, "psi")
  for (sites in list(2:1, c(1, 3), 2L)) {
    newdata <- make_sites(depth[sites], habitat[sites])
    predicted <- predict_link_samples(fit, "psi", newdata = newdata)
    expect_equal(as.numeric(predicted), as.numeric(original[, , sites]))
  }
  expect_error(predict(fit, make_sites(20, "c")), "habitat: c")
})

test_that("predict accepts subsets of species, site and replicate categories", {
  make_data <- function(guild, habitat, method) {
    occumbData(y = array(1L, c(2, length(habitat), 1)),
               spec_cov = list(guild = factor(guild)),
               site_cov = list(habitat = habitat),
               repl_cov = list(method = matrix(method, ncol = 1)))
  }
  habitat <- factor(c("b", "a", "c"), levels = c("c", "a", "b"))
  method <- c("y", "x", "y")
  train <- make_data(c("b", "a"), habitat, method)
  fit <- fit_prediction_model(train, formula_phi_shared = ~ guild,
                              formula_theta = ~ method, formula_psi = ~ habitat)
  draws <- fit@fit$sims.list
  theta <- predict_link_samples(fit, "theta")
  psi <- predict_link_samples(fit, "psi")
  for (sites in list(2:1, 1L)) {
    guild <- if (length(sites) == 1L) c("b", "b") else c("a", "b")
    newdata <- make_data(guild, droplevels(habitat[sites]), method[sites])
    predicted <- predict_link_samples(fit, "phi", newdata = newdata)
    for (i in 1:2) {
      expected <- draws$alpha[, i, 1] + draws$alpha_shared * (guild[i] == "b")
      expect_equal(predicted[, i], expected)
    }
    expect_equal(as.numeric(predict_link_samples(fit, "theta", newdata = newdata)),
                 as.numeric(theta[, , sites, 1]))
    expect_equal(as.numeric(predict_link_samples(fit, "psi", newdata = newdata)),
                 as.numeric(psi[, , sites]))
  }
  expect_error(predict(fit, make_data(c("a", "b"), factor("d"), "x")), "habitat: d")
  expect_error(predict(fit, make_data(c("a", "b"), factor("b"), "z")), "method: z")
  reversed <- factor(c("b", "a"), levels = c("b", "a"))
  expect_error(predict(fit, make_data(c("a", "b"), reversed, method[1:2])),
               "habitat: b, a \\(newdata\\); c, a, b \\(fitted data\\)")
})

test_that("predict restores factor levels before evaluating formula terms", {
  make_sites <- function(habitat) {
    occumbData(y = array(1L, c(2, length(habitat), 2)),
               site_cov = list(habitat = habitat))
  }
  habitat <- factor(c("a", "b", "c", "a"), levels = c("b", "c", "a"))
  train <- make_sites(habitat)
  for (formula in list(~ as.integer(habitat), ~ relevel(habitat, ref = "b"))) {
    fit <- fit_prediction_model(train, formula_psi = formula)
    original <- predict_link_samples(fit, "psi")
    for (sites in list(c(1, 3), 1L)) {
      new_habitat <- droplevels(habitat[sites])
      newdata <- make_sites(new_habitat)
      predicted <- predict_link_samples(fit, "psi", newdata = newdata)
      expect_equal(as.numeric(predicted), as.numeric(original[, , sites]))
      expect_identical(newdata@site_cov$habitat, new_habitat)
    }
  }
})

test_that("shared effects use species factor codes including unused training levels", {
  make_species <- function(guild) {
    occumbData(y = array(1L, c(2, 2, 2)), spec_cov = list(guild = guild))
  }
  train <- make_species(factor(c("a", "c"), levels = c("a", "b", "c")))
  fit <- fit_prediction_model(train, formula_phi_shared = ~ as.integer(guild))
  newdata <- make_species(factor(c("c", "c")))
  predicted <- predict_link_samples(fit, "phi", newdata = newdata)
  draws <- fit@fit$sims.list
  for (i in 1:2) {
    expect_equal(predicted[, i], draws$alpha[, i, 1] + 3 * draws$alpha_shared)
  }
})

test_that("predict silently restores contrasts specified by C() in the formula", {
  old_options <- options(contrasts = c("contr.treatment", "contr.poly"))
  on.exit(options(old_options), add = TRUE)
  make_sites <- function(habitat) {
    occumbData(y = array(1L, c(2, length(habitat), 2)),
               site_cov = list(habitat = factor(habitat)))
  }
  habitat <- c("a", "b", "c", "a")
  train <- make_sites(habitat)
  fit <- fit_prediction_model(train, formula_psi = ~ C(habitat, "contr.sum"))
  original <- predict_link_samples(fit, "psi")
  options(contrasts = c("contr.helmert", "contr.poly"))
  for (legacy in c(FALSE, TRUE)) {
    if (legacy) fit@occumb_args$contrasts <- NULL
    for (sites in list(1:4, c(3, 2), 3L)) {
      newdata <- make_sites(habitat[sites])
      expect_no_warning(predicted <- predict_link_samples(fit, "psi", newdata = newdata))
      expect_equal(as.numeric(predicted), as.numeric(original[, , sites]))
    }
  }
})

test_that("predict uses the factor contrasts from the training data", {
  make_sites <- function(habitat) {
    occumbData(y = array(1L, c(2, length(habitat), 2)),
               site_cov = list(habitat = habitat))
  }
  habitat <- factor(c("a", "b", "a", "b"))
  contrasts(habitat) <- "contr.sum"
  train <- make_sites(habitat)
  fit <- fit_prediction_model(train, formula_psi = ~ habitat)
  gamma <- fit@fit$sims.list$gamma
  original <- predict_link_samples(fit, "psi")
  expect_equal(original[, , 1], gamma[, , 1] + gamma[, , 2])
  expect_equal(original[, , 2], gamma[, , 1] - gamma[, , 2])
  expect_equal(predict_link_samples(fit, "psi", newdata = train), original)
  plain <- make_sites(factor(as.character(habitat)))
  expect_equal(predict_link_samples(fit, "psi", newdata = plain), original)
  single <- make_sites(factor("b"))
  expect_equal(predict_link_samples(fit, "psi", newdata = single)[, , 1], original[, , 2])
  expect_identical(attr(train@site_cov$habitat, "contrasts"), "contr.sum")
})

test_that("predict evaluates character covariates using all training levels", {
  make_sites <- function(habitat) {
    occumbData(y = array(1L, c(2, length(habitat), 2)),
               site_cov = list(habitat = habitat))
  }
  habitat <- c("b", "a", "c", "a")
  train <- make_sites(habitat)
  formulas <- list(~ as.integer(factor(habitat)),
                   ~ C(habitat, "contr.sum"),
                   ~ relevel(factor(habitat), ref = "b"),
                   ~ as.integer(factor(habitat, levels = unique(habitat))))
  for (formula in formulas) {
    fit <- fit_prediction_model(train, formula_psi = formula)
    original <- predict_link_samples(fit, "psi")
    for (sites in list(4:1, c(3, 2), 3L)) {
      newdata <- make_sites(habitat[sites])
      expect_no_warning(predicted <- predict_link_samples(fit, "psi", newdata = newdata))
      expect_identical(dim(predicted), c(40L, 2L, length(sites)))
      expect_equal(as.numeric(predicted), as.numeric(original[, , sites]))
    }
  }
})

test_that("shared effects evaluate character covariates using all training levels", {
  make_data <- function(guild, method) {
    occumbData(y = array(1L, c(2, dim(method))),
               spec_cov = list(guild = guild), repl_cov = list(method = method))
  }
  method <- matrix(c("y", "x", "z", "x"), 2)
  train <- make_data(c("b", "a"), method)
  fit <- fit_prediction_model(train, formula_phi_shared = ~ as.integer(factor(guild)),
                              formula_theta_shared = ~ as.integer(factor(method)))
  newdata <- make_data(c("b", "b"), method[1, 2, drop = FALSE])
  phi <- predict_link_samples(fit, "phi", newdata = newdata)
  theta <- predict_link_samples(fit, "theta", newdata = newdata)
  draws <- fit@fit$sims.list
  for (i in 1:2) {
    expect_equal(phi[, i], draws$alpha[, i, 1] + 2 * draws$alpha_shared)
    expect_equal(theta[, i, 1, 1], draws$beta[, i, 1] + 3 * draws$beta_shared)
  }
})

test_that("predict combines character, factor and scaled covariates", {
  make_sites <- function(habitat, soil, depth) {
    occumbData(y = array(1L, c(2, length(depth), 2)),
               site_cov = list(habitat = habitat, soil = soil, depth = depth))
  }
  habitat <- c("a", "b", "c", "a", "b")
  soil <- factor(c("wet", "dry", "dry", "wet", "wet"), levels = c("wet", "dry"))
  depth <- c(10, 20, 30, 40, 60)
  train <- make_sites(habitat, soil, depth)
  fit <- fit_prediction_model(
    train, formula_psi = ~ as.integer(factor(habitat)) + soil + scale(depth)
  )
  original <- predict_link_samples(fit, "psi")
  for (sites in list(5:1, c(3, 1), 3L)) {
    newdata <- make_sites(habitat[sites], droplevels(soil[sites]), depth[sites])
    predicted <- predict_link_samples(fit, "psi", newdata = newdata)
    expect_equal(as.numeric(predicted), as.numeric(original[, , sites]))
  }
})
