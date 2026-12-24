# Not-in
`%!in%` <- Negate(`%in%`)

# Validation
assert_occumbFit <- function(fit) {
  # Check object classes
  if (!inherits(fit, "occumbFit")) {
    stop("An occumbFit class object is expected for 'fit'\n")
  } else {
    invisible(NULL)
  }
}

# Multinomial log-likelihood
llmulti <- function(y, N, pi) {
  if (N == 0 && all(y == 0)) return(0)
  stats::dmultinom(y, N, pi, log = TRUE)
}

# Run without advancing the caller's random number stream.
with_seed <- function(seed, code) {
  orig.seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (is.null(orig.seed)) {
      rm(list = ".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", orig.seed, envir = globalenv())
    }
  })
  set.seed(seed)
  force(code)
}
