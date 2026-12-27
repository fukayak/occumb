set.seed(1)
### Test data ------------------------------------------------------------------
I <- 2
J <- 2
K <- 2
y <- array(sample.int(I * J * K), dim = c(I, J, K))
spec_cov <- list(cov1 = rnorm(I))
site_cov <- list(cov2 = rnorm(J), cov3 = factor(1:J))
repl_cov <- list(cov4 = matrix(rnorm(J * K), J, K))
data <- occumbData(
  y = y,
  spec_cov = spec_cov,
  site_cov = site_cov,
  repl_cov = repl_cov
)


### Test for occumbData summary() ----------------------------------------------
test_that("summary() has known output for occumbData", {
  expect_snapshot(
    summary(data)
  )
})

### Test for occumbFit summary() -----------------------------------------------
test_that("summary() has known output for occumbFit", {
  expect_snapshot(
    summary(occumb:::internal_fit)
  )
})

test_that("summary() has known output for occumbFit (engine = NIMBLE)", {
  expect_snapshot(
    summary(occumb:::internal_fit_nimble)
  )
})

test_that("saved fits retain their original deviance and DIC output", {
  legacy <- new.env()
  load(test_path("fixtures", "legacy.rda"), envir = legacy)
  old <- legacy$internal_fit
  expect_true(old@fit$calc.DIC)
  expect_output(show(old), "pD = .* and DIC = ")
  expect_output(summary(old), "deviance:")
  expect_output(summary(legacy$internal_fit_nimble), "Saved parameters")
  for (obj in list(old, legacy$internal_fit_nimble)) {
    expect_no_warning(output <- capture.output(summary(obj)))
    expect_true(any(grepl("prior_prec", output)))
    expect_true(any(grepl("prior_ulim", output)))
    p <- get_post_samples(obj, "pi")
    expect_equal(as.vector(get_post_summary(obj, "pi")[, "mean"]),
                 as.vector(apply(p, 2:4, mean)))
    expect_no_error(gof(obj, stats = "deviance", plot = FALSE))
  }
})
