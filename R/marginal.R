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

# One site and replicate at a time. Rows are draws and columns are species.
draw_conditional_pi <- function(phi, u, y) {
  if (any(!is.finite(phi) | phi <= 0)) stop("Invalid phi.", call. = FALSE)
  if (!all(u %in% 0:1)) stop("Invalid u.", call. = FALSE)
  if (any(u[, y > 0, drop = FALSE] == 0)) {
    stop("Positive count with u = 0.", call. = FALSE)
  }
  # With zero or one active species the answer is u itself. The all-zero
  # vector marks an empty active set and is not a probability distribution.
  multi <- rowSums(u) > 1
  if (!any(multi)) return(u)
  active <- u[multi, , drop = FALSE] == 1
  b <- sweep(phi[multi, , drop = FALSE], 2L, y, "+")
  x <- matrix(-Inf, nrow(active), ncol(active))
  x[active] <- log_gamma_draws(b[active])
  shift <- x[cbind(seq_len(nrow(x)), max.col(x, ties.method = "first"))]
  if (any(!is.finite(shift))) stop("Invalid log gamma draws.", call. = FALSE)
  p <- exp(x - shift)
  p <- p / rowSums(p)
  if (any(p[, y > 0, drop = FALSE] <= 0)) {
    stop("Zero probability for a positive count.", call. = FALSE)
  }
  u[multi, ] <- p
  u
}

restore_pi_chain <- function(x, y, phi_type, fixed_u) {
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

  # phi is already on the response scale and includes shared effects.
  # Only column indices are repeated across sites and replicates.
  phi_cols <- rep_len(phi_cols, length(y))
  for (k in seq_len(dims[3])) for (j in seq_len(dims[2])) {
    ij <- seq_len(I) + I * (j - 1L)
    ijk <- ij + I * dims[2] * (k - 1L)
    u <- x[, u_cols[ijk], drop = FALSE]
    u[, is.na(u_cols[ijk])] <- 1
    if (has_z) {
      z <- x[, z_cols[ij], drop = FALSE]
      if (!all(z %in% 0:1) || any(u > z, na.rm = TRUE)) {
        stop("Inconsistent u and z.", call. = FALSE)
      }
    }
    phi <- x[, phi_cols[ijk], drop = FALSE]
    out[, length(keep) + ijk] <- draw_conditional_pi(phi, u, y[, j, k])
  }
  if (inherits(x, "mcmc")) {
    attr(out, "mcpar") <- attr(x, "mcpar")
    class(out) <- class(x)
  }
  out
}

# Apply once before summarization. Accept NIMBLE matrices / lists and JAGS
# mcmc.list objects without changing chain boundaries or thinning metadata.
# fixed_u is TRUE only when positive counts were supplied as observed u.
restore_pi_samples <- function(samples, y, phi_type, seeds, fixed_u = FALSE) {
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
  for (i in seq_along(samples)) {
    chain <- with_seed(seeds[i], restore_pi_chain(samples[[i]], y, phi_type, fixed_u))
    if (i > 1L && !identical(colnames(chain), colnames(samples[[1]]))) {
      if (!setequal(colnames(chain), colnames(samples[[1]]))) {
        stop("Inconsistent sample columns across chains.", call. = FALSE)
      }
      chain <- chain[, colnames(samples[[1]]), drop = FALSE]
    }
    samples[[i]] <- chain
  }
  if (single) samples[[1]] else samples
}
