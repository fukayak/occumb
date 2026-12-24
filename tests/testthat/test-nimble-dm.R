test_that("NIMBLE uses the marginalized observation for each phi indexing scheme", {
  for (type in c("i", "ij", "ijk")) {
    code <- write_nimble_model(type, "i", "i", FALSE, FALSE, FALSE,
                               1, NULL, 1, NULL, 1, NULL)
    expect_equal(sum(grepl("~ dOccumbDM(", code, fixed = TRUE)), 1)
    expect_false(any(grepl("\\b(r|pi)\\[|sum_ur|is_pos|dmulti\\(|dgamma\\(", code)))
    expect_true(any(grepl("dlkj_corr_cholesky", code)))
  }
})

test_that("NIMBLE density matches the independent urn and log products", {
  skip_if_not_installed("nimble")
  suppressMessages(attach_nimble_package())
  suppressMessages(with_nimble_dm({
    density <- get("dOccumbDM", globalenv())
    f <- function(y, phi, u) density(y, phi, u, sum(y), 1L)
    errors <- dm_grid_errors(f)
    expect_lt(max(errors$probability, errors$normalization), 1e-10)
    expect_lt(max(dm_precision(f)$error_lbeta), 1e-9)
    expect_equal(f(c(3, 0), c(1, 1), c(0, 1)), -Inf)
    expect_equal(f(c(0, 0), c(1, 1), c(0, 0)), 0)
    expect_equal(density(c(3, 0), c(1, 1), c(1, 1), 3, 0L), 0.25)
    expect_equal(density(c(3, 0), c(1, 1), c(1, 1), 4, 0L), 0)
  }))
  expect_false(nimble::isUserDefined("dOccumbDM"))
  expect_error(suppressMessages(with_nimble_dm(stop("test cleanup"))), "test cleanup")
  expect_false(nimble::isUserDefined("dOccumbDM"))
  expect_false(exists("dOccumbDM", envir = globalenv(), inherits = FALSE))
  expect_false(exists("rOccumbDM", envir = globalenv(), inherits = FALSE))
})

test_that("Restoration seeds are repeatable, distinct and separate from MCMC", {
  seeds <- c(1L, 2L, 2L, .Machine$integer.max)
  inits <- lapply(seeds, function(s) list(.RNG.seed = s))
  restored <- nimble_pi_seeds(inits)
  expect_identical(restored, nimble_pi_seeds(inits))
  expect_length(restored, length(seeds))
  expect_false(any(restored %in% seeds))
  expect_false(anyDuplicated(restored) > 0)
  expect_true(all(is.finite(as.integer(restored))))
})
