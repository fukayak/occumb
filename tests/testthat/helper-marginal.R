# Independent Polya urn calculation for small counts. The multinomial
# coefficient accounts for all orderings of the same sequence of reads.
urn_probability <- function(y, phi, u) {
  if (any(y > 0 & u == 0)) return(0)
  a <- phi * u
  p <- factorial(sum(y)) / prod(factorial(y))
  for (i in rep(seq_along(y), y)) {
    p <- p * a[i] / sum(a)
    a[i] <- a[i] + 1
  }
  p
}

dm_grid_errors <- function(loglik) {
  states <- as.matrix(expand.grid(rep(list(0:1), 3)))
  shapes <- list(c(0.5, 1, 1.5), c(1e-6, 0.05, 3))
  cases <- expand.grid(depth = c(0L, 1L, 10L), shape = seq_along(shapes),
                       state = seq_len(nrow(states)))
  errors <- lapply(seq_len(nrow(cases)), function(i) {
    n <- cases$depth[i]
    phi <- shapes[[cases$shape[i]]]
    u <- states[cases$state[i], ]
    y <- as.matrix(expand.grid(0:n, 0:n))
    y <- y[rowSums(y) <= n, , drop = FALSE]
    y <- cbind(y, n - rowSums(y))
    p <- exp(apply(y, 1, loglik, phi = phi, u = u))
    q <- apply(y, 1, urn_probability, phi = phi, u = u)
    c(count = length(p), probability = max(abs(p - q)),
      normalization = abs(sum(p) - as.numeric(n == 0 || any(u == 1))))
  })
  cbind(cases, do.call(rbind, errors))
}

# Independent sum of log rising products divided by factorials.
dm_precision <- function(loglik) {
  product_term <- function(a, n) {
    k <- seq_len(n)
    terms <- log(a + (k - 1)) - log(k)
    # Kahan summation keeps the reference accurate even on platforms
    # where sum() has no extended-precision accumulator.
    total <- 0
    compensation <- 0
    for (term in terms) {
      adjusted <- term - compensation
      next_total <- total + adjusted
      compensation <- (next_total - total) - adjusted
      total <- next_total
    }
    total
  }
  shapes <- list(small = c(1e-6, 2e-6, 3e-6), ordinary = c(0.25, 2, 1),
                 large = c(1e16, 2e16, 3e16), mixed = c(1e-6, 1e12, 3))
  cases <- expand.grid(shape = names(shapes), depth = c(10L, 10000L),
                       stringsAsFactors = FALSE)
  errors <- lapply(seq_len(nrow(cases)), function(i) {
    phi <- shapes[[cases$shape[i]]]
    n <- cases$depth[i]
    y <- c(n / 5, 4 * n / 5, 0)
    ref <- sum(mapply(product_term, phi, y)) - product_term(sum(phi), n)
    direct <- lfactorial(n) - sum(lfactorial(y)) +
      (lgamma(sum(phi)) - lgamma(sum(phi) + n)) +
      sum(lgamma(phi + y) - lgamma(phi))
    ll <- loglik(y, phi, rep(1L, 3))
    c(reference = ref, error_lbeta = abs(ll - ref), error_lgamma = abs(direct - ref))
  })
  cbind(cases, do.call(rbind, errors))
}

# Estimate conditional moments and Monte Carlo standard errors for each
# active species. The latter use the variability of squared deviations.
pi_moments <- function(draw, n = 50000L) {
  check <- function(y, phi, u) {
    repeat_rows <- function(x) matrix(x, n, length(x), byrow = TRUE)
    p <- draw(repeat_rows(phi), repeat_rows(u), y)
    active <- u == 1
    stopifnot(all(p[, !active] == 0), max(abs(rowSums(p) - 1)) < 1e-12,
              all(p[, y > 0] > 0))
    b <- (phi + y)[active]
    B <- sum(b)
    mu <- b / B
    v <- b * (B - b) / (B^2 * (B + 1))
    p <- p[, active]
    data.frame(depth = sum(y), species = which(active), mean = colMeans(p),
               expected_mean = mu, se_mean = sqrt(v / n),
               variance = apply(p, 2, var), expected_variance = v,
               se_variance = apply(sweep(p, 2, mu)^2, 2, sd) / sqrt(n))
  }
  rbind(check(c(3, 0, 2), c(1, 0.25, 3), c(1, 1, 1)),
        check(c(0, 0, 0), c(0.1, 1, 0.5), c(1, 0, 1)))
}

# Check both sides of the posterior predictive comparison draw by draw.
# Replay the same multinomial draws and evaluate the log mass directly.
expect_gof_draws <- function(fit) {
  y <- fit@data@y
  p <- get_post_samples(fit, "pi")
  deviance <- function(counts, prob) {
    pos <- counts > 0
    -2 * (lfactorial(sum(counts)) - sum(lfactorial(counts)) +
            sum(counts[pos] * log(prob[pos])))
  }
  set.seed(631)
  ref <- vapply(seq_len(dim(p)[1]), function(m) {
    obs <- sim <- 0
    for (j in seq_len(dim(y)[2])) for (k in seq_len(dim(y)[3])) {
      x <- y[, j, k]
      if (sum(x) == 0) next
      prob <- p[m, , j, k]
      obs <- obs + deviance(x, prob)
      sim <- sim + deviance(rmultinom(1, sum(x), prob), prob)
    }
    c(obs, sim)
  }, numeric(2))
  set.seed(631)
  out <- gof(fit, stats = "deviance", plot = FALSE)
  expect_equal(out@stats_obs, ref[1, ], tolerance = 1e-10)
  expect_equal(out@stats_rep, ref[2, ], tolerance = 1e-10)
  for (stat in c("Freeman_Tukey", "chi_squared")) {
    out <- gof(fit, stats = stat, plot = FALSE)
    expect_true(all(is.finite(c(out@stats_obs, out@stats_rep, out@p_value))))
  }
  expect_identical(get_post_samples(fit, "pi"), p)
}
