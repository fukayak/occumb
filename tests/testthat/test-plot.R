### Test for plot() occumbFit --------------------------------------------------
test_that("plot() has known output for occumbFit", {
  plot_occumbFit <- function() plot(occumb:::internal_fit, parameters = "pi")
  vdiffr::expect_doppelganger(
    title = "occumbFit",
    fig = plot_occumbFit
  )
})

test_that("plot() has known output for occumbFit (engine = NIMBLE)", {
  plot_occumbFit <- function() plot(occumb:::internal_fit_nimble, parameters = "pi")
  vdiffr::expect_doppelganger(
    title = "occumbFit_nimble",
    fig = plot_occumbFit
  )
})

test_that("plot() still supports saved fits from both engines", {
  legacy <- new.env()
  load(test_path("fixtures", "legacy.rda"), envir = legacy)
  pdf(nullfile())
  on.exit(dev.off())
  expect_no_error(plot(legacy$internal_fit))
  expect_no_error(plot(legacy$internal_fit_nimble))
})

### Test for plot() gof --------------------------------------------------------
test_that("plot() has known output for gof", {
  plot_gof <- function() plot(occumb:::gof_ft)
  vdiffr::expect_doppelganger(
    title = "gof",
    fig = plot_gof
  )
})
