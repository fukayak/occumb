test_that("Conditional pi draws have Dirichlet means and variances", {
  m <- with_seed(624, pi_moments(draw_conditional_pi))
  # Allow six Monte Carlo standard errors for each moment.
  expect_true(all(abs(m$mean - m$expected_mean) < 6 * m$se_mean))
  expect_true(all(abs(m$variance - m$expected_variance) < 6 * m$se_variance))
})

test_that("Empty, singleton and tiny active sets normalize without 0/0", {
  u <- rbind(c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 1, 1))
  phi <- matrix(1e-6, 4, 3)
  p <- with_seed(84, draw_conditional_pi(phi, u, c(0, 0, 0)))
  expect_equal(p[1:2, ], u[1:2, ])
  expect_true(all(is.finite(p)))
  expect_equal(rowSums(p), c(0, 1, 1, 1))
  expect_true(all(p[u == 0] == 0))
  p <- with_seed(9, draw_conditional_pi(phi[2:3, ], u[2:3, ], c(1, 0, 0)))
  expect_true(all(p[, 1] > 0))
  expect_equal(p[1, ], c(1, 0, 0))
  expect_error(draw_conditional_pi(phi, u, c(0, 1, 0)), "Positive count")
})

test_that("Indexed phi draws are aligned across sites, replicates and samples", {
  y <- array(rep(0:3, 10), c(10, 2, 2))
  ijk <- expand.grid(i = 1:10, j = 1:2, k = 1:2)
  u <- matrix(1, 3, 40)
  colnames(u) <- with(ijk, sprintf("u[%d, %d, %d]", i, j, k))
  pi_names <- with(ijk, sprintf("pi[%d,%d,%d]", i, j, k))
  labels <- list(i = sprintf("phi[%d]", 1:10),
                 ij = with(ijk[1:20, ], sprintf("phi[%d, %d]", i, j)),
                 ijk = with(ijk, sprintf("phi[%d, %d, %d]", i, j, k)))
  for (type in names(labels)) {
    phi <- matrix(seq_len(length(labels[[type]]) * 3), 3)
    colnames(phi) <- labels[[type]]
    x <- cbind(u, phi, "alpha_shared[1]" = 100)
    x <- x[, order(colnames(x))]
    result <- restore_pi_samples(x, y, type, 42)
    expect_identical(tail(colnames(result), 40), pi_names)
    expect_equal(result[, "alpha_shared[1]"], rep(100, 3))
    # With all shapes >= 1 the ordinary Gamma construction gives an
    # independent check of the mapping for every row, including species 10.
    expected <- with_seed(42, {
      p <- matrix(0, 3, 40)
      for (k in 1:2) for (j in 1:2) {
        cols <- 1:10 + 10 * (j - 1) + 20 * (k - 1)
        ix <- switch(type, i = 1:10, ij = 1:10 + 10 * (j - 1), ijk = cols)
        b <- sweep(phi[, ix], 2, y[, j, k], "+")
        g <- matrix(rgamma(length(b), b), 3)
        p[, cols] <- g / rowSums(g)
      }
      p
    })
    expect_equal(unname(result[, pi_names]), expected, tolerance = 1e-14)
  }
})

test_that("Only known u may be omitted, including when all counts are positive", {
  y <- array(c(1, 0, 0, 0), c(2, 1, 2))
  x <- cbind("phi[1,1]" = c(1, 2), "phi[2, 1]" = 3,
             "u[2,1,2]" = c(1, 0), "u[2,1,1]" = c(0, 1), "u[1,1,2]" = 0)
  p <- restore_pi_samples(x, y, "ij", 42, fixed_u = TRUE)
  expect_equal(unname(p[1, 3:6]), c(1, 0, 0, 1))
  expect_equal(unname(p[2, 5:6]), c(0, 0))
  expect_true(all(p[2, 3:4] > 0))
  expect_identical(p, restore_pi_samples(cbind(x, "u[1,1,1]" = 1), y, "ij", 42))
  all_fixed <- restore_pi_samples(x[, 1:2], y + 1, "ij", 42, fixed_u = TRUE)
  expect_true(all(all_fixed[, 3:6] > 0))
  expect_error(restore_pi_samples(x, y, "ij", 42), "Missing u")
  expect_error(restore_pi_samples(x[, -3], y, "ij", 42, TRUE), "Missing u")
  expect_error(restore_pi_samples(x[, -1], y, "ij", 42, TRUE), "Missing phi")
  expect_error(restore_pi_samples(cbind(x, "u[2, 1, 1]" = 1), y, "ij", 42, TRUE),
               "Duplicate")
  expect_error(restore_pi_samples(cbind(x, "u[3,1,1]" = 1), y, "ij", 42, TRUE),
               "Invalid u index")
  expect_error(restore_pi_samples(cbind(x, "u[1,1,1]" = 0), y, "ij", 42, TRUE),
               "Positive count")
  expect_error(restore_pi_samples(cbind(x, "u[1,1,1]" = NA), y, "ij", 42),
               "Invalid u")
  expect_error(restore_pi_samples(cbind(x, "z[1,1]" = 1, "z[2,1]" = 0), y,
                                  "ij", 42, TRUE), "Inconsistent u and z")
  expect_error(restore_pi_samples(p, y, "ij", 42), "already contain pi")
})

test_that("Chains retain iteration metadata and use separate reproducible streams", {
  y <- array(c(1, 0), c(2, 1, 1))
  x <- cbind("phi[1]" = 1:12, "phi[2]" = 1, "u[1,1,1]" = 1,
             "u[2,1,1]" = 1, "r[1,1,1]" = 1, "LL[1,1]" = 0, dummy = 0)
  chain <- coda::mcmc(x, start = 101, thin = 5)
  samples <- coda::mcmc.list(chain, chain)
  set.seed(999)
  before <- .Random.seed
  out <- restore_pi_samples(samples, y, "i", c(13, 14))
  expect_identical(.Random.seed, before)
  expect_identical(out, restore_pi_samples(samples, y, "i", 13))
  expect_identical(out[[2]], restore_pi_samples(chain, y, "i", 14))
  expect_false(identical(out[[1]], out[[2]]))
  expect_s3_class(out, "mcmc.list")
  expect_identical(attr(out[[1]], "mcpar"), c(101, 156, 5))
  expect_identical(colnames(out[[1]]), c("phi[1]", "phi[2]", "pi[1,1,1]", "pi[2,1,1]"))
  expect_equal(as.numeric(out[[1]][, 1]), 1:12)
  expect_error(restore_pi_samples(samples, y, "i", c(5, 5)), "distinct")
  expect_error(restore_pi_samples(x[, -1], y, "i", 4), "Missing phi")
  expect_identical(.Random.seed, before)
})

test_that("Public samples and summaries use the same saved pi draws", {
  y <- array(c(2, 1, 0, 0), c(2, 1, 2), dimnames = list(c("a", "b"), "s", c("r1", "r2")))
  x <- cbind("phi[1]" = 1:12, "phi[2]" = 1, "u[1,1,1]" = 1, "u[2,1,1]" = 1,
             "u[1,1,2]" = 0, "u[2,1,2]" = rep(0:1, 6))
  chains <- restore_pi_samples(list(x, x[, rev(seq_len(ncol(x)))]), y, "i", 74)
  fit <- nimbleSummary(chains)
  args <- list(formula_phi = "~1", formula_theta = "~1", formula_psi = "~1",
               formula_phi_shared = "~1", formula_theta_shared = "~1",
               formula_psi_shared = "~1")
  obj <- methods::new("occumbFit", fit = fit, data = occumbData(y),
                      engine = "nimble", occumb_args = args)
  p <- get_post_samples(obj, "pi")
  expect_identical(dim(p), c(24L, 2L, 1L, 2L))
  expect_identical(attr(p, "label")$Species, c("a", "b"))
  expect_identical(p, get_post_samples(obj, "pi"))
  expect_identical(as.vector(p), as.vector(do.call(rbind, chains)[, 3:6]))
  summary <- get_post_summary(obj, "pi")
  expect_equal(unname(summary[, "mean"]), colMeans(matrix(p, 24)))
  expect_equal(unname(summary[, "sd"]), apply(matrix(p, 24), 2, sd))
  expect_equal(unname(summary[, "50%"]), apply(matrix(p, 24), 2, median))
  expect_false("u" %in% names(fit$sims.list))
  expect_equal(as.vector(fit$mean$pi), unname(summary[, "mean"]))
  # The single cell still has all three model dimensions.
  scalar <- matrix(1:12, ncol = 1, dimnames = list(NULL, "phi"))
  one <- restore_pi_samples(scalar, array(1, c(1, 1, 1)), "ijk", 2, TRUE)
  one_fit <- nimbleSummary(one)
  expect_identical(dim(one_fit$sims.list$pi), c(12L, 1L, 1L, 1L))
  expect_identical(dim(one_fit$mean$pi), rep(1L, 3))
})
