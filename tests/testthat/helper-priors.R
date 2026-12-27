fit_with_legacy_priors <- function(...) {
  warnings <- character()
  fit <- withCallingHandlers(
    occumb(...),
    deprecatedWarning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, deprecation_warnings = warnings)
}
