# Reference log likelihood for a single site and replicate, after integrating
# out the independent gamma variables. Only detected species must be active.
dm_loglik <- function(y, phi, u) {
  stopifnot(length(y) == length(phi), length(y) == length(u),
            all(is.finite(y) & y >= 0 & y == floor(y)), all(u %in% 0:1))
  positive <- y > 0
  if (any(positive & u == 0)) return(-Inf)
  if (!any(positive) || sum(u) == 1) return(0)
  active <- phi[u == 1]
  stopifnot(all(is.finite(active) & active > 0))
  # log((a)_n / n!) for n > 0. Avoid subtracting two large log-gammas.
  term <- function(a, n) -lbeta(a, n) - log(n)
  sum(term(phi[positive], y[positive])) - term(sum(active), sum(y))
}

# JAGS can fix u at the positive counts. Zeros leave u unknown, including
# entire replicates with zero depth.
observed_u <- function(y) {
  u <- array(NA_integer_, dim(y))
  u[y > 0] <- 1L
  u
}

marginal_monitors <- function(params) {
  params[params == "pi"] <- "u"
  params
}

# Generate the expected column names in R array order, including singleton
# dimensions. Matching these names avoids lexicographic sorting of indices.
node_labels <- function(name, dims) {
  indices <- arrayInd(seq_len(prod(dims)), dims)
  suffix <- do.call(paste, c(as.list(as.data.frame(indices)), sep = ","))
  paste0(name, "[", suffix, "]")
}

# Return the column for each element of a monitored array. Only nodes fixed
# by the data may be missing. A single scalar may have lost all its indices.
node_columns <- function(labels, name, expected, fixed = FALSE) {
  cols <- which(labels == name | startsWith(labels, paste0(name, "[")))
  actual <- labels[cols]
  if (length(expected) == 1L) actual[actual == name] <- expected
  if (anyDuplicated(actual)) stop("Duplicate ", name, " column.", call. = FALSE)
  if (any(!actual %in% expected)) stop("Invalid ", name, " index.", call. = FALSE)
  index <- cols[match(expected, actual)]
  if (any(is.na(index) & !fixed)) stop("Missing ", name, " column.", call. = FALSE)
  index
}

# Draw independent log Gamma(b, 1) values. For b < 1 the identity
# Gamma(b) = Gamma(1 + b) * U^(1/b) avoids underflow before normalization.
log_gamma_draws <- function(b) {
  small <- b < 1
  x <- log(stats::rgamma(length(b), shape = b + small))
  x[small] <- x[small] + log(stats::runif(sum(small))) / b[small]
  x
}

# Recover the linear predictor only for the requested draws of one species.
# Use the design matrices supplied to the sampler, including shared effects.
calculate_log_phi <- function(x, labels, n_species, phi_type, cov_phi, cov_phi_shared,
                              draws, species, site, replicate) {
  covariates <- switch(phi_type, i = cov_phi, ij = cov_phi[site, ],
                       ijk = cov_phi[site, replicate, ])
  dims <- c(n_species, length(covariates))
  alpha_cols <- node_columns(labels, "alpha", node_labels("alpha", dims))
  alpha_cols <- matrix(alpha_cols, nrow = n_species)[species, ]
  eta <- x[draws, alpha_cols, drop = FALSE] %*% covariates
  if (!is.null(cov_phi_shared)) {
    shared <- switch(phi_type, i = cov_phi_shared[species, ],
                     ij = cov_phi_shared[species, site, ],
                     ijk = cov_phi_shared[species, site, replicate, ])
    shared_cols <- node_columns(labels, "alpha_shared", node_labels("alpha_shared", length(shared)))
    eta <- eta + x[draws, shared_cols, drop = FALSE] %*% shared
  }
  as.vector(eta)
}

# One exceptional draw on the active set. For tiny shapes, all log Gammas
# can overflow to -Inf. The following mixture guarantees one shape >= 1:
# Dir(b) = sum_i (b_i / sum(b)) Dir(b + e_i) (Sethuraman, 1994, Lemma 3.2).
draw_extreme_conditional_pi <- function(log_phi, y, use_mixture) {
  b <- exp(log_phi) + y
  if (use_mixture) {
    # All counts are zero. The relative weights survive even when exp() is 0.
    weights <- exp(log_phi - max(log_phi))
    chosen <- sample.int(length(b), 1L, prob = weights)
    b[chosen] <- b[chosen] + 1
  }
  # If b rounds to zero its Gamma draw has negligible mass after the
  # boost. At overflow, relative Gamma SD 1/sqrt(b) is below precision.
  log_draws <- rep(-Inf, length(b))
  is_regular <- b > 0 & is.finite(b)
  log_draws[is_regular] <- log_gamma_draws(b[is_regular])
  log_draws[is.infinite(b)] <- log_phi[is.infinite(b)]
  p <- exp(log_draws - max(log_draws))
  p / sum(p)
}

# Group exceptional entries by species so that each regression is evaluated
# in one call. The indices in draws refer to the original chain.
recover_log_phi <- function(phi, active, needs_log, draws, get_log_phi, fail) {
  log_phi <- matrix(NA_real_, nrow(phi), ncol(phi))
  log_phi[active] <- log(phi[active])
  for (species in which(colSums(needs_log) > 0)) {
    rows <- which(needs_log[, species])
    original_draws <- draws[rows]
    if (!is.null(get_log_phi)) {
      log_phi[rows, species] <- tryCatch(
        get_log_phi(original_draws, species),
        error = function(e) fail(conditionMessage(e), original_draws[1], species)
      )
    }
    bad <- which(!is.finite(log_phi[rows, species]))
    if (length(bad)) fail("Non-finite log phi.", original_draws[bad[1]], species)
  }
  log_phi
}

stop_pi_error <- function(reason, chain, draw, species, site, replicate) {
  stop(sprintf("%s (chain %d, draw %d, species %d, site %d, replicate %d)",
               reason, chain, draw, species, site, replicate), call. = FALSE)
}

# One site and replicate at a time. Rows are draws and columns are species.
draw_conditional_pi <- function(phi, u, y, get_log_phi = NULL, chain = 1L,
                                site = 1L, replicate = 1L) {
  fail <- function(reason, draw, species) {
    stop_pi_error(reason, chain, draw, species, site, replicate)
  }
  if (!all(u %in% 0:1)) {
    index <- arrayInd(which(!u %in% 0:1)[1], dim(u))
    fail("Invalid u.", index[1], index[2])
  }
  positive <- which(y > 0)
  if (any(u[, positive, drop = FALSE] == 0)) {
    index <- which(u[, positive, drop = FALSE] == 0, arr.ind = TRUE)[1, ]
    fail("Positive count with u = 0.", index[1], positive[index[2]])
  }
  # With zero or one active species the answer is u itself. The all-zero
  # vector marks an empty active set and is not a probability distribution.
  multi <- rowSums(u) > 1
  if (!any(multi)) return(u)

  # Select the mixture before sampling. The margin protects log(U)/b near
  # the smallest normal double without changing any of the shapes.
  threshold <- 32 * .Machine$double.xmin
  if (any(!is.finite(phi) | phi < threshold)) {
    active <- u == 1 & multi
    invalid <- active & (is.na(phi) | phi < 0)
    if (any(invalid)) {
      index <- which(invalid, arr.ind = TRUE)[1, ]
      fail("Invalid phi.", index[1], index[2])
    }
    use_mixture <- multi & length(positive) == 0L & rowSums(active & phi >= threshold) == 0
    needs_log <- active & (phi < .Machine$double.xmin | is.infinite(phi))
    draws <- which(use_mixture | rowSums(needs_log) > 0)
    if (length(draws)) {
      log_phi <- recover_log_phi(phi[draws, , drop = FALSE], active[draws, , drop = FALSE],
                                 needs_log[draws, , drop = FALSE], draws, get_log_phi, fail)
      for (i in seq_along(draws)) {
        draw <- draws[i]
        species <- which(active[draw, ])
        p <- draw_extreme_conditional_pi(log_phi[i, species], y[species], use_mixture[draw])
        if (any(!is.finite(p))) {
          fail("Invalid log gamma draws.", draw, species[which(!is.finite(p))[1]])
        }
        u[draw, species] <- p
      }
      multi[draws] <- FALSE
    }
  }

  # Preserve the original vectorized draw order on ordinary inputs.
  if (any(multi)) {
    active <- u[multi, , drop = FALSE] == 1
    b <- sweep(phi[multi, , drop = FALSE], 2L, y, "+")
    x <- matrix(-Inf, nrow(active), ncol(active))
    x[active] <- log_gamma_draws(b[active])
    shift <- x[cbind(seq_len(nrow(x)), max.col(x, ties.method = "first"))]
    if (any(!is.finite(shift))) {
      row <- which(!is.finite(shift))[1]
      fail("Invalid log gamma draws.", which(multi)[row], which(active[row, ])[1])
    }
    p <- exp(x - shift)
    u[multi, ] <- p / rowSums(p)
  }
  if (any(u[, positive, drop = FALSE] <= 0)) {
    index <- which(u[, positive, drop = FALSE] <= 0, arr.ind = TRUE)[1, ]
    fail("Zero probability for a positive count.", index[1], positive[index[2]])
  }
  u
}

restore_pi_chain <- function(x, y, phi_type, fixed_u, cov_phi = NULL,
                             cov_phi_shared = NULL, chain = 1L) {
  if (!is.matrix(x) || !nrow(x) || is.null(colnames(x))) {
    stop("Expected a nonempty sample matrix with column names.", call. = FALSE)
  }
  dims <- dim(y)
  I <- dims[1]
  labels <- gsub("\\s", "", colnames(x))
  if (anyDuplicated(labels)) stop("Duplicate sample column.", call. = FALSE)
  variables <- sub("\\[.*$", "", labels)
  if ("pi" %in% variables) stop("Samples already contain pi.", call. = FALSE)
  phi_dims <- switch(phi_type, i = dims[1], ij = dims[1:2], ijk = dims)
  phi_labels <- node_labels("phi", phi_dims)
  phi_cols <- node_columns(labels, "phi", phi_labels)
  u_labels <- node_labels("u", dims)
  u_cols <- node_columns(labels, "u", u_labels, fixed = fixed_u & y > 0)
  has_z <- "z" %in% variables
  if (has_z) {
    z_cols <- node_columns(labels, "z", node_labels("z", dims[1:2]))
  }

  # Keep only public variables. Order phi and pi by numeric indices even
  # when the sampler supplies columns in a different order.
  keep <- which(variables %in% set_params_monitored(TRUE, TRUE, TRUE))
  keep[variables[keep] == "phi"] <- phi_cols
  labels[phi_cols] <- phi_labels
  names_out <- c(labels[keep], sub("^u", "pi", u_labels))
  out <- matrix(NA_real_, nrow(x), length(names_out),
                dimnames = list(rownames(x), names_out))
  out[, seq_along(keep)] <- x[, keep, drop = FALSE]

  # Resolve coefficient columns only if the response scale loses precision.
  get_log_phi <- if (!is.null(cov_phi)) function(draws, species) {
    calculate_log_phi(x, labels, I, phi_type, cov_phi, cov_phi_shared,
                      draws, species, j, k)
  }
  phi_cols <- rep_len(phi_cols, length(y))
  for (k in seq_len(dims[3])) for (j in seq_len(dims[2])) {
    ij <- seq_len(I) + I * (j - 1L)
    ijk <- ij + I * dims[2] * (k - 1L)
    u <- x[, u_cols[ijk], drop = FALSE]
    u[, is.na(u_cols[ijk])] <- 1
    if (has_z) {
      z <- x[, z_cols[ij], drop = FALSE]
      if (!all(z %in% 0:1) || any(u > z, na.rm = TRUE)) {
        index <- arrayInd(which(!z %in% 0:1 | u > z)[1], dim(z))
        stop_pi_error("Inconsistent u and z.", chain, index[1], index[2], j, k)
      }
    }
    phi <- x[, phi_cols[ijk], drop = FALSE]
    out[, length(keep) + ijk] <- draw_conditional_pi(phi, u, y[, j, k],
                                                     get_log_phi, chain, j, k)
  }
  if (inherits(x, "mcmc")) {
    attr(out, "mcpar") <- attr(x, "mcpar")
    class(out) <- class(x)
  }
  out
}

# Count each draw once, without expanding shared phi across sites or
# replicates, or duplicating the entire matrix of phi draws.
count_rounded_phi_draws <- function(chain) {
  affected <- logical(nrow(chain))
  for (column in which(startsWith(colnames(chain), "phi["))) {
    phi <- chain[, column]
    affected <- affected | phi == 0 | phi == Inf
  }
  sum(affected, na.rm = TRUE)
}

# Apply once before summarization. Accept NIMBLE matrices / lists and JAGS
# mcmc.list objects without changing chain boundaries or thinning metadata.
# fixed_u is TRUE only when positive counts were supplied as observed u.
restore_pi_samples <- function(samples, y, phi_type, seeds, fixed_u = FALSE,
                               cov_phi = NULL, cov_phi_shared = NULL) {
  stopifnot(length(dim(y)) == 3L, all(dim(y) > 0),
            all(is.finite(y) & y >= 0 & y == floor(y)),
            is.character(phi_type), length(phi_type) == 1L, phi_type %in% c("i", "ij", "ijk"),
            is.logical(fixed_u), length(fixed_u) == 1L, !is.na(fixed_u))
  single <- is.matrix(samples)
  if (single) samples <- list(samples)
  stopifnot(is.list(samples), length(samples) > 0L)
  if (is.numeric(seeds) && length(seeds) == 1L) {
    seeds <- as.double(seeds) + seq_along(samples) - 1
  }
  if (!is.numeric(seeds) || length(seeds) != length(samples) ||
      !all(is.finite(seeds) & abs(seeds) <= .Machine$integer.max & seeds == floor(seeds)) ||
      anyDuplicated(seeds)) {
    stop("Supply one distinct integer seed per chain.", call. = FALSE)
  }
  affected <- 0L
  for (i in seq_along(samples)) {
    chain <- with_seed(seeds[i], restore_pi_chain(samples[[i]], y, phi_type, fixed_u,
                                                  cov_phi, cov_phi_shared, i))
    affected <- affected + count_rounded_phi_draws(chain)
    if (i > 1L && !identical(colnames(chain), colnames(samples[[1]]))) {
      if (!setequal(colnames(chain), colnames(samples[[1]]))) {
        stop("Inconsistent sample columns across chains.", call. = FALSE)
      }
      chain <- chain[, colnames(samples[[1]]), drop = FALSE]
    }
    samples[[i]] <- chain
  }
  if (affected > 0) {
    warning(affected, " of ", sum(vapply(samples, nrow, integer(1))),
            " saved draws contain zero or infinite phi. ",
            "Restored pi, but posterior summaries of phi may be unreliable.", call. = FALSE)
  }
  if (single) samples[[1]] else samples
}
