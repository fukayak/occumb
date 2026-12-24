test_that("DM probabilities agree with an urn for every count and activity pattern", {
  errors <- dm_grid_errors(dm_loglik)
  expect_equal(sum(errors$count), (1 + 3 + 66) * 8 * 2)
  expect_lt(max(errors$probability), 1e-10)
  expect_lt(max(errors$normalization), 1e-10)
  expect_identical(dm_loglik(c(3, 0), c(1, 1), c(0, 1)), -Inf)
  expect_identical(dm_loglik(c(0, 0), c(1, 1), c(0, 0)), 0)
  expect_identical(dm_loglik(c(3, 0), c(1, 1), c(1, 0)), 0)
  expect_equal(dm_loglik(c(3, 0), c(1, 1), c(1, 1)), log(1/4))
})

test_that("Log probabilities remain accurate for extreme shapes and large depths", {
  errors <- dm_precision(dm_loglik)
  # At N = 10000 individual log products are of order 3e5.
  expect_lt(max(errors$error_lbeta), 1e-9)
})

test_that("Marginal initial states and monitors match the observation scheme", {
  y <- array(c(2L, 0L, 0L, 0L, 1L, 3L, 0L, 4L), c(2, 2, 2))
  data <- occumbData(y)
  const <- set_const(data)
  margs <- set_modargs(~1, ~1, ~1, ~1, ~1, ~1, data)
  dat <- set_data(const, margs, 0.1, 5)
  expect_identical(dat$y, y)
  expect_equal(dat$N, matrix(c(2, 0, 4, 4), 2))
  expect_true("r" %in% names(set_inits(const, margs, dat)()))
  for (fixed in c(FALSE, TRUE)) {
    if (fixed) dat$u <- observed_u(y)
    init <- set_inits(const, margs, dat, marginal = TRUE)()
    expect_false("r" %in% names(init))
    expect_identical(is.na(init$u), fixed & y > 0)
    if (fixed) {
      expect_identical(is.na(dat$u), y == 0)
      init$u[y > 0] <- dat$u[y > 0]
    }
    expect_true(all(init$u[y > 0] == 1))
    expect_true(all(init$u %in% 0:1))
    expect_true(all(init$u <= as.vector(init$z)))
  }
  expect_true(all(observed_u(array(1, c(1, 1, 2))) == 1))
  params <- set_params_monitored(TRUE, TRUE, TRUE)
  monitored <- marginal_monitors(params)
  expect_identical(setdiff(params, monitored), "pi")
  expect_identical(setdiff(monitored, params), "u")
  expect_true("phi" %in% monitored)
  expect_false("r" %in% monitored)
})
