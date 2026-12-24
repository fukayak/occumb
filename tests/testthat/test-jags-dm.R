test_that("JAGS uses a single marginalized likelihood and keeps detection nodes", {
  for (type in c("i", "ij", "ijk")) {
    code <- write_jags_model(type, "i", "i", FALSE, FALSE, FALSE)
    expect_equal(sum(grepl("dummy[j, k] ~ ", code, fixed = TRUE)), 1L)
    expect_true(any(grepl("u[i, j, k] ~ dbern(z[i, j] * theta[i])", code, fixed = TRUE)))
    expect_false(any(grepl("\\b(r|pi)\\[|sum_ur|dmulti\\(|dgamma\\(", code)))
  }
})

test_that("JAGS likelihood gives the analytical posterior for two species", {
  # The last site exercises cancellation in differences of large log-gammas.
  y <- array(c(3, 0, 0, 0, 0, 0, 2, 1, 3, 0, 2000, 8000), c(2, 6, 1))
  dat <- set_data_jags(list(I = 2, J = 6, K = 1, y = y, N = colSums(y)))
  dat$phi <- matrix(c(1, 1, 1, 1, 2, 3, 1e-5, 0.5, 0.02, 1, 1e16, 2e16), 2)
  dat$theta <- c(0.4, 0.4)
  dat$z <- matrix(1, 2, dat$J)
  dat$u[, 2, 1] <- 0
  dat$u[, 3, 1] <- c(0, 1)
  dat$u[2, 5, 1] <- 0
  file <- tempfile()
  on.exit(unlink(file))
  for (direct in unique(c(rjags::jags.version() >= "5", FALSE))) {
    # Fix phi, z and theta and retain the generated observation and u models.
    code <- write_jags_model("ij", "i", "i", FALSE, FALSE, FALSE, direct)
    writeLines(c(code[seq_len(grep("# Species site occupancy", code) - 1L)], "}"), file)
    set.seed(12)
    fit <- jagsUI::jags(dat, parameters.to.save = c("u", "LL"), model.file = file,
                        n.chains = 1, n.iter = 50000, DIC = FALSE, verbose = FALSE)
    u2 <- fit$samples[[1]][, "u[2,1,1]"]
    ll <- fit$sims.list$LL
    # Likelihoods 1 and 1/4 give posterior odds 1:6. The tolerance is
    # over six binomial standard errors for 50,000 independent draws.
    expect_lt(abs(mean(u2) - 1/7), 0.01)
    expect_lt(max(abs(ll[, 1, 1] + u2 * log(4))), 1e-10)
    for (j in 2:dat$J) {
      ref <- dm_loglik(y[, j, 1], dat$phi[, j], dat$u[, j, 1])
      expect_lt(max(abs(ll[, j, 1] - ref)), 1e-9)
    }
  }
})

test_that("DIC is disabled and JAGS summaries use the restored draws", {
  y <- array(1:8, c(2, 2, 2))
  run <- function(...) {
    set.seed(417)
    occumb(data = occumbData(y), n.chains = 2, n.iter = 60, n.thin = 2,
           n.burnin = 20, prior_prec = 0.1, prior_ulim = 5, verbose = FALSE, ...)
  }
  expect_no_warning(obj <- run(store.data = TRUE))
  expect_no_warning(off <- run(DIC = FALSE))
  expect_warning(on <- run(DIC = TRUE), "Ignoring DIC = TRUE", fixed = TRUE)
  f <- obj@fit
  expect_s3_class(f, "jagsUI")
  expect_s3_class(f$samples, "mcmc.list")
  for (item in list(f, off@fit, on@fit)) {
    expect_false(item$calc.DIC)
    expect_false(any(c("DIC", "pD") %in% names(item)))
    expect_identical(item$samples, f$samples)
    expect_identical(item$summary, f$summary)
    expect_identical(item$parameters, set_params_monitored(FALSE, FALSE, FALSE))
  }
  expect_false(any(c("data", "inits") %in% names(off@fit)))
  expect_true(all(f$data$u == 1))
  expect_true(all(is.na(f$inits[[1]]$u)))
  expect_false("r" %in% names(f$inits[[1]]))
  expect_identical(f$mcmc.info$end.values, f$samples[20, ])
  expect_equal(coda::thin(f$samples), 2)
  draws <- do.call(rbind, f$samples)
  expect_identical(rownames(f$summary), colnames(draws))
  expect_identical(unique(strip_params(colnames(draws))), f$parameters)
  for (field in c("sims.list", "mean", "sd", "q2.5", "q25", "q50", "q75",
                  "q97.5", "Rhat", "n.eff", "overlap0", "f")) {
    expect_identical(names(f[[field]]), f$parameters)
  }
  p <- get_post_samples(obj, "pi")
  cols <- grep("^pi\\[", colnames(draws))
  expect_identical(dim(p), c(40L, dim(y)))
  expect_identical(as.vector(p), as.vector(draws[, cols]))
  expect_true(all(p > 0))
  expect_equal(as.vector(apply(p, c(1, 3, 4), sum)), rep(1, 160))
  expect_equal(get_post_summary(obj, "pi")[, "mean"], colMeans(draws[, cols]))
  expect_equal(as.vector(f$sd$pi), unname(apply(draws[, cols], 2, stats::sd)))
  expect_identical(p, get_post_samples(obj, "pi"))
})

test_that("Partially observed u and codaOnly work with zero-depth replicates", {
  y <- array(c(3, 0, 0, 0, 2, 1, 0, 4), c(2, 2, 2))
  data <- occumbData(y, site_cov = list(site = c(-1, 1)))
  set.seed(418)
  obj <- occumb(formula_phi = ~site, data = data, n.chains = 1, n.iter = 40,
                n.burnin = 10, n.thin = 1, prior_prec = 0.1, prior_ulim = 5,
                codaOnly = c("pi", "z"), store.data = TRUE, verbose = FALSE)
  f <- obj@fit
  expect_identical(f$data$y, y)
  expect_equal(f$data$N[2, 1], 0)
  expect_identical(is.na(f$data$u), y == 0)
  expect_identical(is.na(f$inits[[1]]$u), y > 0)
  expect_false(any(strip_params(rownames(f$summary)) %in% c("pi", "z", "u")))
  expect_true(is.na(f$sd$pi))
  expect_equal(f$mean$pi, apply(f$sims.list$pi, 2:4, mean))
  expect_identical(f$mcmc.info$end.values, f$samples[30, ])
  p <- get_post_samples(obj, "pi")
  expect_true(all(matrix(p, 30)[, y > 0] > 0))
  total <- matrix(apply(p, c(1, 3, 4), sum), 30)
  expect_true(all(abs(total[, colSums(y) > 0] - 1) < 1e-12))
  expect_true(all(total[, 2] == 0 | abs(total[, 2] - 1) < 1e-12))
})
