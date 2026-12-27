with_nimble_dm <- local({
  # Keep the quoted code outside the function so covr leaves NIMBLE's type
  # declarations intact. Capture it here so it travels with the function
  # when sent to parallel workers.
  definition <- quote(nimble::nimbleFunction(
    buildDerivs = list(run = list(ignore = "i")),
    run = function(x = double(1), shape = double(1), uvec = double(1),
                   N = double(0), log = integer(0, default = 0)) {
      returnType(double(0))
      lp <- 0.0
      if (sum(x) != N) {
        if (log == 1) return(-Inf)
        return(0.0)
      }
      if (N > 0) {
        # The active set can change between evaluations. Keep u in the
        # arithmetic for A, including for species with zero observed reads.
        total <- sum(shape * uvec)
        for (i in 1:length(x)) {
          n <- x[i]
          if (n > 0) {
            if (uvec[i] < 0.5) {
              if (log == 1) return(-Inf)
              return(0.0)
            }
            a <- shape[i]
            # log((a)_n / n!) = -lbeta(n, a) - log(n). NIMBLE has no
            # compiled lbeta. Recover it from dbeta at 0 < q <= 1/2,
            # avoiding both lgamma cancellation and rounding q to 1.
            q <- n / (2.0 * n + a)
            term <- dbeta(q, n, a, log = TRUE) - (n - 1.0) * log(q) -
              (a - 1.0) * log1p(-q) - log(n)
            lp <- lp + term
          }
        }
        q <- N / (2.0 * N + total)
        lp <- lp - (dbeta(q, N, total, log = TRUE) - (N - 1.0) * log(q) -
                      (total - 1.0) * log1p(-q) - log(N))
      }
      if (log == 1) return(lp)
      return(exp(lp))
    }
  ))

  # NIMBLE's compiler resolves user distributions in the global environment.
  # Scope the registration and the generated simulation stub to this model.
  function(code) {
    env <- globalenv()
    if (nimble::isUserDefined("dOccumbDM") ||
        exists("dOccumbDM", env, inherits = FALSE) ||
        exists("rOccumbDM", env, inherits = FALSE)) {
      stop("The name dOccumbDM or rOccumbDM is already in use.", call. = FALSE)
    }
    assign("dOccumbDM", eval(definition), envir = env)
    on.exit({
      if (nimble::isUserDefined("dOccumbDM")) {
        nimble::deregisterDistributions("dOccumbDM", userEnv = env)
      }
      bindings <- intersect(c("dOccumbDM", "rOccumbDM"), ls(env))
      rm(list = bindings, envir = env)
    })
    # Every response is observed, including zero-depth replicates. NIMBLE's
    # default simulation stub is sufficient and is removed on exit.
    suppressMessages(nimble::registerDistributions(list(dOccumbDM = list(
      BUGSdist = "dOccumbDM(shape, uvec, N)", discrete = TRUE,
      types = c("value = double(1)", "shape = double(1)", "uvec = double(1)",
                "N = double(0)")
    )), userEnv = env, verbose = FALSE))
    force(code)
  }
})
