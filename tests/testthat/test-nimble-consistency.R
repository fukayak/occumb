skip_on_cran()
skip_if_not_installed("nimble")
skip_if_not(identical(Sys.getenv("OCCUMB_TEST_NIMBLE_CONSISTENCY"), "true"),
            message = "Engine consistency tests skipped. Set OCCUMB_TEST_NIMBLE_CONSISTENCY=true to run.")

### Tests for engine consistency between NIMBLE and JAGS ----------------------
### These tests verify that occumbFit objects produced by the NIMBLE engine
### have a structure consistent with JAGS engine results, ensuring all
### downstream functions work equally with both engines.

# Null model fixtures
set.seed(42)
I <- 2; J <- 2; K <- 2
y <- array(sample.int(I * J * K), dim = c(I, J, K))
dimnames(y) <- list(c("sp1", "sp2"), c("s1", "s2"), c("r1", "r2"))
data_null <- occumbData(y = y)

mcmc_args <- list(n.chains = 2, n.burnin = 20, n.thin = 2, n.iter = 60,
                  verbose = FALSE)

fit_jags <- do.call(occumb, c(list(data = data_null), mcmc_args))
fit_nimble <- do.call(occumb,
                      c(list(data = data_null, engine = "NIMBLE"), mcmc_args))

# Covariate model with one missing replicate and one undetected species
y_cov <- y
y_cov[, 1, 2] <- 0
y_cov[2, 2, 1] <- 0
data_cov <- occumbData(
  y = y_cov,
  spec_cov = list(cov1 = c(-1, 1)),
  site_cov = list(cov2 = c(-1, 1))
)

fit_cov <- function(engine, parallel = FALSE) {
  set.seed(730)
  args <- c(list(formula_psi_shared = ~ cov1, formula_theta = ~ cov2,
                 data = data_cov, engine = engine, parallel = parallel),
            mcmc_args)
  if (engine == "NIMBLE") args$seed <- 730L
  if (parallel) args$n.cores <- 2L
  do.call(occumb, args)
}
fit_jags_cov <- fit_cov("JAGS")
fit_nimble_cov <- fit_cov("NIMBLE")
fits <- list(fit_jags, fit_nimble, fit_jags_cov, fit_nimble_cov)

# Single-chain fits shared by the pi and goodness-of-fit tests
data_repl <- occumbData(y = y_cov,
                        repl_cov = list(cov3 = matrix(c(-1, 0.5, 1, -0.5), J, K)))
replicate_fits <- lapply(c("JAGS", "NIMBLE"), function(engine) {
  set.seed(731)
  occumb(formula_phi = ~ cov3, data = data_repl, engine = engine,
         n.chains = 1, n.burnin = 20, n.thin = 2, n.iter = 60, verbose = FALSE)
})
default_fits <- c(fits, replicate_fits)

null_model_params <- c("z", "pi", "phi", "theta", "psi",
                       "alpha", "beta", "gamma", "Mu", "sigma", "rho")

test_that("NIMBLE restores pi once before summarizing posterior samples", {
  f <- fit_nimble@fit
  expect_true(any(grepl("dOccumbDM(", f$model$model_code_strings, fixed = TRUE)))
  expect_false(any(c("r", "u") %in% names(f$sims.list)))
  draws <- do.call(rbind, f$samples)
  cols <- grep("^pi\\[", colnames(draws))
  p <- get_post_samples(fit_nimble, "pi")
  expect_identical(as.vector(p), as.vector(draws[, cols]))
  expect_true(all(p > 0)) # The null fixture has strictly positive counts.
  expect_equal(as.vector(apply(p, c(1, 3, 4), sum)), rep(1, dim(p)[1] * J * K))
  expect_equal(as.vector(f$mean$pi), unname(colMeans(draws[, cols])))
  expect_identical(p, get_post_samples(fit_nimble, "pi"))
})

## Group 1: occumbFit slot-level structure ------------------------------------
test_that("occumbFit slots have correct types for both engines", {
  expect_identical(fit_jags@engine, "jags")
  expect_identical(fit_nimble@engine, "nimble")

  expect_s4_class(fit_jags@data, "occumbData")
  expect_s4_class(fit_nimble@data, "occumbData")

  expect_identical(names(fit_jags@occumb_args), names(fit_nimble@occumb_args))

  expect_true(inherits(fit_jags@fit, "jagsUI"))
  expect_true(inherits(fit_nimble@fit, "jagsUI"))
})

test_that("both engines use weakly informative priors by default", {
  for (obj in default_fits) {
    expect_equal(obj@occumb_args$prior_prec, 0.25)
    expect_identical(obj@occumb_args$sigma_prior, "half-normal")
    expect_true(all(obj@fit$sims.list$sigma > 0))
  }
})

## Group 2: fit@fit top-level elements ----------------------------------------
test_that("fit@fit has required top-level elements for both engines", {
  required_names <- c("sims.list", "summary", "mcmc.info",
                      "parameters", "parallel", "run.date", "samples")
  expect_true(all(required_names %in% names(fit_jags@fit)))
  expect_true(all(required_names %in% names(fit_nimble@fit)))
})

## Group 3: $sims.list structure ----------------------------------------------
# Parameter order in sims.list may differ between engines; tests compare
# by name (set equality and name-based access) so order does not matter.
test_that("sims.list has the same parameters with consistent dimensions", {
  names_jags   <- names(fit_jags@fit$sims.list)
  names_nimble <- names(fit_nimble@fit$sims.list)

  expect_setequal(names_jags, names_nimble)

  # Each parameter has the same array shape (excluding the samples dimension)
  for (param in names_jags) {
    dim_jags   <- dim(fit_jags@fit$sims.list[[param]])
    dim_nimble <- dim(fit_nimble@fit$sims.list[[param]])
    if (!is.null(dim_jags) && length(dim_jags) > 1) {
      expect_identical(dim_jags[-1], dim_nimble[-1],
                       info = paste("sims.list dim mismatch for", param))
    }
    # Both should be numeric
    expect_true(is.numeric(fit_jags@fit$sims.list[[param]]),
                info = paste("JAGS sims.list not numeric for", param))
    expect_true(is.numeric(fit_nimble@fit$sims.list[[param]]),
                info = paste("NIMBLE sims.list not numeric for", param))
  }
})

## Group 4: $summary structure ------------------------------------------------
test_that("summary matrix has consistent structure", {
  expected_cols <- c("mean", "sd", "2.5%", "25%", "50%", "75%", "97.5%",
                     "Rhat", "n.eff", "overlap0", "f")
  expect_identical(colnames(fit_jags@fit$summary), expected_cols)
  expect_identical(colnames(fit_nimble@fit$summary), expected_cols)

  expect_setequal(rownames(fit_jags@fit$summary),
                  rownames(fit_nimble@fit$summary))
})

## Group 5: $mcmc.info structure ----------------------------------------------
test_that("mcmc.info has required fields for NIMBLE", {
  required_fields <- c("n.chains", "n.iter", "n.burnin", "n.thin",
                       "n.samples", "elapsed.mins")
  expect_true(all(required_fields %in% names(fit_nimble@fit$mcmc.info)))

  expect_true(is.numeric(fit_nimble@fit$mcmc.info$n.chains))
  expect_true(is.numeric(fit_nimble@fit$mcmc.info$n.samples))
  expect_true(is.numeric(fit_nimble@fit$mcmc.info$elapsed.mins))
})

## Group 6: $parameters, $parallel, $run.date, $samples -----------------------
test_that("Auxiliary fit elements are consistent", {
  expect_true(is.character(fit_nimble@fit$parameters))
  expect_setequal(fit_jags@fit$parameters, fit_nimble@fit$parameters)

  expect_true(is.logical(fit_nimble@fit$parallel))

  expect_true(inherits(fit_nimble@fit$run.date, "POSIXt"))

  expect_true(inherits(fit_nimble@fit$samples, "mcmc.list"))
  expect_equal(coda::nchain(fit_nimble@fit$samples),
               fit_nimble@fit$mcmc.info$n.chains)
})

## Group 7: Downstream functions work without error ---------------------------
test_that("show() works for both engines", {
  for (obj in fits) {
    expect_output(show(obj), "pi\\[")
    expect_false(any(grepl("\\b(DIC|pD|deviance)\\b", capture.output(show(obj)))))
  }
})

test_that("summary() works for both engines", {
  for (obj in fits) expect_output(summary(obj), "Saved parameters")
})

test_that("plot() works for both engines", {
  pdf(nullfile())
  on.exit(dev.off())
  for (obj in fits) expect_no_error(plot(obj))
})

test_that("get_post_samples() works for both engines on all parameters", {
  for (param in null_model_params) {
    samples_jags   <- get_post_samples(fit_jags, param)
    samples_nimble <- get_post_samples(fit_nimble, param)
    if (!is.null(dim(samples_jags)) && length(dim(samples_jags)) > 1) {
      expect_identical(dim(samples_jags)[-1], dim(samples_nimble)[-1],
                       info = paste("get_post_samples dim mismatch for", param))
    }
  }
})

test_that("get_post_summary() works for both engines on all parameters", {
  for (param in null_model_params) {
    summary_jags   <- get_post_summary(fit_jags, param)
    summary_nimble <- get_post_summary(fit_nimble, param)
    if (!is.null(dim(summary_jags))) {
      expect_identical(colnames(summary_jags), colnames(summary_nimble),
                       info = paste("get_post_summary colnames mismatch for", param))
    } else {
      expect_identical(names(summary_jags), names(summary_nimble),
                       info = paste("get_post_summary names mismatch for", param))
    }
  }
})

test_that("predict() reproduces fitted values for both engines", {
  for (obj in fits) for (param in c("phi", "theta", "psi")) {
    pred <- predict(obj, parameter = param, type = "samples")
    expect_equal(as.vector(pred), as.vector(get_post_samples(obj, param)))
  }
})

test_that("both engines expose the saved pi draws and their means", {
  for (obj in default_fits) {
    draws <- do.call(rbind, obj@fit$samples)
    p <- draws[, grep("^pi\\[", colnames(draws))]
    expect_identical(as.vector(get_post_samples(obj, "pi")), as.vector(p))
    expect_equal(get_post_summary(obj, "pi")[, "mean"], colMeans(p))
  }
})

test_that("gof() uses saved pi draws for both engines", {
  for (obj in default_fits) {
    expect_gof_draws(obj)
  }
})

test_that("both engines support local and regional survey design", {
  set.seed(632)
  local <- data.frame(K = 2, N = 100)
  regional <- data.frame(J = 2, local)
  for (obj in fits) {
    u <- c(eval_util_L(local, obj)$Utility, eval_util_R(regional, obj)$Utility)
    expect_length(u, 2)
    expect_true(all(is.finite(u) & u >= 0 & u <= I))
  }
})

## Group 8: Covariate model consistency ---------------------------------------
test_that("Covariate model produces consistent structure", {
  expect_true("gamma_shared" %in% names(fit_jags_cov@fit$sims.list))
  expect_true("gamma_shared" %in% names(fit_nimble_cov@fit$sims.list))

  expect_setequal(names(fit_jags_cov@fit$sims.list),
                  names(fit_nimble_cov@fit$sims.list))
  expect_setequal(rownames(fit_jags_cov@fit$summary),
                  rownames(fit_nimble_cov@fit$summary))
})

test_that("Parallel refits with the same seeds preserve draws and summaries", {
  for (obj in list(fit_jags_cov, fit_nimble_cov)) {
    refit <- fit_cov(toupper(obj@engine), parallel = TRUE)
    expect_true(refit@fit$parallel)
    expect_equal(refit@fit$mcmc.info$n.thin, 2)
    for (ch in 1:2) {
      expect_identical(refit@fit$samples[[ch]], obj@fit$samples[[ch]])
    }
    expect_identical(refit@fit$summary, obj@fit$summary)
    expect_identical(get_post_samples(refit, "pi"), get_post_samples(obj, "pi"))
    expect_identical(get_post_samples(refit, "gamma_shared"),
                     get_post_samples(obj, "gamma_shared"))
  }
})

## Group 9: Validity of correlation matrices ----------------------------------
test_that("rho columns, labels and matrices agree for four effects", {
  labels <- c("rho[1,2]", "rho[1,3]", "rho[2,3]", "rho[1,4]", "rho[2,4]", "rho[3,4]")
  for (obj in list(fit_jags_cov, fit_nimble_cov)) {
    draws <- do.call(rbind, obj@fit$samples)
    expect_identical(grep("^rho\\[", colnames(draws), value = TRUE), labels)
    rho <- get_post_samples(obj, "rho")
    s <- get_post_summary(obj, "rho", output_dataframe = TRUE)
    expect_identical(rownames(s), labels)
    expect_equal(s$mean, unname(colMeans(draws[, labels])))
    upper <- upper.tri(diag(4))
    expect_equal(as.vector(matrix(rho, nrow(draws))[, upper[1:3, ]]),
                 as.vector(draws[, labels]))
    for (v in seq_len(nrow(draws))) {
      r <- diag(4)
      r[upper] <- draws[v, labels]
      r[lower.tri(r)] <- t(r)[lower.tri(r)]
      expect_gt(min(eigen(r, symmetric = TRUE, only.values = TRUE)$values), -1e-8)
    }
  }
})

test_that("single-chain fits with replicate covariates restore pi", {
  for (obj in replicate_fits) {
    expect_identical(dim(get_post_samples(obj, "pi")), c(20L, dim(y_cov)))
  }
})

test_that("Posterior samples of rho form positive definite matrices in NIMBLE", {
  M <- 4
  data_repl_cov <- occumbData(
    y = y,
    repl_cov = list(cov3 = matrix(c(-1, 0.5, 1, -0.5), J, K))
  )
  fit <- occumb(formula_phi = ~ cov3, data = data_repl_cov, engine = "NIMBLE",
                n.chains = 2, n.burnin = 1000, n.thin = 1, n.iter = 3000,
                seed = TRUE, verbose = FALSE)

  rho <- fit@fit$sims.list$rho
  expect_equal(dim(rho)[-1], c(M - 1, M))
  min_eigenvalues <- apply(rho, 1, function(rho_draw) {
    correlation <- rbind(rho_draw, NA)
    correlation[lower.tri(correlation)] <- t(correlation)[lower.tri(correlation)]
    diag(correlation) <- 1
    min(eigen(correlation, symmetric = TRUE, only.values = TRUE)$values)
  })
  # Allow for rounding errors in nearly singular matrices
  expect_true(all(min_eigenvalues > -1e-8))
})

## Legacy priors --------------------------------------------------------------
legacy_results <- lapply(c("JAGS", "NIMBLE"), function(engine) {
  set.seed(731)
  fit_with_legacy_priors(formula_phi = ~ cov3, data = data_repl, engine = engine,
                         n.chains = 1, n.burnin = 20, n.thin = 2, n.iter = 60,
                         prior_prec = 1, prior_ulim = 1, verbose = FALSE)
})

test_that("both engines issue one deprecation warning for legacy priors", {
  for (result in legacy_results) {
    expect_length(result$deprecation_warnings, 1L)
  }
})

test_that("both engines respect the legacy uniform prior on sigma", {
  for (result in legacy_results) {
    expect_identical(result$fit@occumb_args$sigma_prior, "uniform")
    expect_true(all(result$fit@fit$sims.list$sigma < 1))
  }
})
