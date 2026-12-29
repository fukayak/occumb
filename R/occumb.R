#' @include classes.R occumbData.R
NULL

# Class for model-fit results of occumb
setClass("occumbFit", slots = c(fit = "jagsUI",
                                data = "occumbData",
                                engine = "character",
                                occumb_args = "list"))

#' @title Model-fitting function.
#' @description \code{occumb()} fits the community site-occupancy model for eDNA
#'  metabarcoding (Fukaya et al. 2022) and returns a model-fit object containing
#'  posterior samples.
#' @details
#'  \code{occumb()} allows the fitting of a range of community site
#'  occupancy models, including covariates at different levels of the data
#'  generation process.
#'  The most general form of the model can be written as follows (the notation
#'  follows that of the original article; see Fukaya et al. (2022) or
#'  \href{https://fukayak.github.io/occumb/articles/model_specification.html}{the package vignette}).
#'
#'  Sequence read counts:
#'  \deqn{(y_{1jk}, ..., y_{Ijk}) \sim \textrm{Multinomial}((\pi_{1jk}, ...,  \pi_{Ijk}), N_{jk}),}{y[1:I, j, k] ~ Multinomial(pi[1:I, j, k], N[j, k]),}
#'  \deqn{\pi_{ijk} = \frac{u_{ijk}r_{ijk}}{\sum_m u_{mjk}r_{mjk}},}{pi[i, j, k] = (u[i, j, k] * r[i, j, k]) / sum(u[1:I, j, k] * r[1:I, j, k]),}
#'
#'  Relative frequency of species sequences:
#'  \deqn{r_{ijk} \sim \textrm{Gamma}(\phi_{ijk}, 1),}{r[i, j, k] ~ Gamma(phi[i, j, k], 1),}
#'
#'  Capture of species sequences:
#'  \deqn{u_{ijk} \sim \textrm{Bernoulli}(z_{ij}\theta_{ijk}),}{u[i, j, k] ~ Bernoulli(z[i, j] * theta[i, j, k]),}
#'
#'  Site occupancy of species:
#'  \deqn{z_{ij} \sim \textrm{Bernoulli}(\psi_{ij}),}{z[i, j] ~ Bernoulli(psi[i, j]),}
#'  where the variations of \eqn{\phi}{phi}, \eqn{\theta}{theta}, and
#'  \eqn{\psi}{psi} are modeled by specifying model formulas in
#'  \code{formula_phi}, \code{formula_theta}, \code{formula_psi},
#'  \code{formula_phi_shared}, \code{formula_theta_shared}, and
#'  \code{formula_psi_shared.}
#'  Each parameter may have species-specific effects and effects that are common
#'  across species, where the former is specified by \code{formula_phi},
#'  \code{formula_theta}, and \code{formula_psi}, whereas
#'  \code{formula_phi_shared}, \code{formula_theta_shared}, and
#'  \code{formula_psi_shared} specify the latter.
#'  As species-specific intercepts are specified by default, the intercept
#'  terms in \code{formula_phi_shared}, \code{formula_theta_shared}, and
#'  \code{formula_psi_shared} are always ignored.
#'  Covariate terms must be found in the names of the list elements stored
#'  in the \code{spec_cov}, \code{site_cov}, or \code{repl_cov} slots in the dataset
#'  object provided with the \code{data} argument.
#'  Covariates are modeled using the log link function for \eqn{\phi}{phi}
#'  and logit link function for \eqn{\theta}{theta} and \eqn{\psi.}{psi.}
#'
#'  When both prior arguments are omitted, \code{occumb()} uses its default prior
#'  distributions. Specifically, each community mean (\code{Mu}) and shared effect
#'  has a normal prior with mean 0 and standard deviation 2. Each between-species
#'  standard deviation (\code{sigma}) has a half-normal prior with scale 1.
#'  These priors apply to intercepts and slopes for all three parameters on their
#'  respective link scales. Both engines use an LKJ(1) prior on the correlation
#'  matrix (Lewandowski et al. 2009), uniform over all positive definite correlation
#'  matrices.
#'
#'  The prior on a slope refers to a one-unit change in its covariate.
#'  Consider centering and scaling continuous covariates before calling
#'  \code{\link{occumbData}()}. Use the same means and standard deviations
#'  when preparing new data for prediction.
#'
#'  If you supply \code{prior_prec} or \code{prior_ulim}, \code{occumb()}
#'  issues a deprecation warning and uses the legacy priors. Community means
#'  and shared effects then have normal priors with precision \code{prior_prec}
#'  (inverse variance), and each between-species standard deviation
#'  (\code{sigma}) has a uniform prior from 0 to \code{prior_ulim}.
#'  Both engines retain the LKJ(1) prior on the correlation matrix.
#'  In this legacy mode, an omitted argument takes the value shown in the
#'  function signature. To use the former defaults for these arguments,
#'  specify \code{prior_prec = 1e-4} and \code{prior_ulim = 1e4}.
#'  Both arguments will be removed in a future release.
#'
#'  See \href{https://fukayak.github.io/occumb/articles/model_specification.html}{the package vignette}
#'  for details on the model specifications in \code{occumb()}.
#'
#'  The \code{data} argument requires a dataset object to be generated using
#'  \code{\link{occumbData}()}.
#'
#'  The model is fit using the \code{\link[jagsUI]{jags}()} function of the
#'  \href{https://cran.r-project.org/package=jagsUI}{jagsUI} package (when
#'  \code{engine = “JAGS”}) or the \href{https://cran.r-project.org/package=nimble}{nimble}
#'  package (when \code{engine = “NIMBLE”}), where
#'  Markov chain Monte Carlo (MCMC) methods are used to
#'  obtain posterior samples of the parameters and latent variables.
#'  A set of random initial values is used to perform an MCMC run.
#'
#'  Both engines integrate out the latent gamma variable \eqn{r} using a
#'  Dirichlet-multinomial likelihood. For each saved draw, \eqn{\pi} is
#'  sampled from its conditional posterior given \eqn{\phi}, \eqn{u} and
#'  the observed counts. If a replicate has zero total reads and no species
#'  is captured in a given draw, the cell probabilities are undefined.
#'  In this case, \code{occumb()} stores a vector of zeros for \eqn{\pi}.
#'
#'  With \code{engine = "JAGS"} and \code{parallel = FALSE} (the default),
#'  all chains are run in a single R process. With JAGS 4, chains are updated
#'  sequentially. With JAGS 5, however, if your JAGS build supports multiple
#'  threads, it can update chains in parallel using one thread per chain, even
#'  when \code{parallel = FALSE} and \code{n.cores = 1}. Therefore, with JAGS 5,
#'  users need to take the parallel execution of chains into account when fitting
#'  multiple models in parallel or working with a limited number of CPU cores.
#'
#'  The \pkg{jagsUI} package provides a \link[jagsUI:update]{method} for the
#'  \code{\link[stats:update]{stats::update}()} generic function. However,
#'  updating models fitted with \code{occumb()} is not supported. Applying
#'  \code{update()} to the underlying \pkg{jagsUI} object bypasses the
#'  reconstruction of posterior samples of \code{pi} required by
#'  \code{\link{gof}()}. To obtain additional posterior samples, refit the
#'  model with \code{occumb()} using a larger value of \code{n.iter}.
#' @param formula_phi A right-hand side formula describing species-specific
#'        effects of sequence relative dominance (\eqn{\phi}).
#' @param formula_theta A right-hand side formula describing species-specific
#'        effects of sequence capture probability (\eqn{\theta}).
#' @param formula_psi A right-hand side formula describing species-specific
#'        effects of occupancy probability (\eqn{\psi}).
#' @param formula_phi_shared A right-hand side formula describing effects of
#'        sequence relative dominance (\eqn{\phi}) that are common across
#'        species. The intercept term is ignored (see Details).
#' @param formula_theta_shared A right-hand side formula describing effects of
#'        sequence capture probability (\eqn{\theta}) that are common across
#'        species.
#'        The intercept term is ignored (see Details).
#' @param formula_psi_shared A right-hand side formula describing effects of
#'        occupancy probability (\eqn{\psi}) that are common across species.
#'        The intercept term is ignored (see Details).
#' @param prior_prec Deprecated. Precision of the legacy normal priors.
#'        Omit both prior arguments to use the current defaults.
#' @param prior_ulim Deprecated. Upper bound of the legacy uniform priors.
#'        See Details for the effect of specifying either argument.
#' @param data A dataset supplied as an \code{\link{occumbData}} class object.
#' @param n.chains Number of Markov chains to run.
#' @param n.adapt Number of iterations to run in the JAGS adaptive phase.
#'        Ignored when \code{engine = "NIMBLE"}.
#' @param n.burnin Number of iterations at the beginning of the chain to discard.
#' @param n.thin Thinning rate. Must be a positive integer.
#' @param n.iter Total number of iterations per chain (including burn-in).
#' @param parallel If \code{TRUE}, use separate R worker processes to run
#'   MCMC chains in parallel. With \code{engine = "JAGS"}, chains may also
#'   run in parallel when \code{parallel = FALSE} (see Details).
#' @param engine Character string specifying the MCMC backend used for model
#'   fitting. Either `"JAGS"` (default; via \code{\link[jagsUI]{jags}()}) or
#'   `"NIMBLE"` (via the \pkg{nimble} package).
#' @param ... Additional arguments passed to the MCMC engine function.
#'   When \code{engine = "JAGS"}, these are passed to
#'   \code{\link[jagsUI]{jags}()}.
#'   The \code{n.cores} argument is effective only when \code{parallel = TRUE}.
#'   DIC is not calculated. If \code{DIC = TRUE} is supplied,
#'   \code{occumb()} issues a warning and ignores the argument.
#'   When \code{engine = "NIMBLE"}, the following arguments are accepted:
#'   \describe{
#'     \item{\code{n.cores}}{The number of cores used when \code{parallel = TRUE}.
#'       Defaults to \code{parallel::detectCores() - 1} (minimum 1), capped at
#'       \code{n.chains}.}
#'     \item{\code{seed}}{Random seed control for MCMC chains.
#'       If \code{TRUE}, chain \eqn{i} is seeded with \eqn{i}.
#'       If a single number, chain \eqn{i} is seeded with \code{seed + i - 1}.
#'       If a numeric vector of length \code{n.chains}, each element is used
#'       as the seed for the corresponding chain.
#'       If omitted, a seed is drawn for each chain from R's current random
#'       number stream. With \code{FALSE}, \code{set.seed(NULL)} is called
#'       before drawing the seeds.}
#'     \item{\code{store.data}}{Logical; if \code{TRUE}, store the input data
#'       and initial values in the returned object. Defaults to \code{FALSE}.}
#'     \item{\code{verbose}}{Logical; controls NIMBLE's verbosity.
#'       If unspecified (default), NIMBLE's own default settings are used.}
#'   }
#' @return  An S4 object of the \code{occumbFit} class containing the results of
#'          the model fitting and the supplied dataset.
#' @section References:
#'      K. Fukaya, N. I. Kondo, S. S. Matsuzaki and T. Kadoya (2022)
#'      Multispecies site occupancy modelling and study design for spatially
#'      replicated environmental DNA metabarcoding. \emph{Methods in Ecology
#'      and Evolution} \strong{13}:183--193.
#'      \doi{10.1111/2041-210X.13732}
#'
#' D. Lewandowski, D. Kurowicka and H. Joe (2009)
#' Generating random correlation matrices based on vines and extended onion
#' method. \emph{Journal of Multivariate Analysis} \strong{100}:1989--2001.
#' \doi{10.1016/j.jmva.2009.04.008}
#' @examples
#' # Generate the smallest random dataset (2 species * 2 sites * 2 reps)
#' I <- 2 # Number of species
#' J <- 2 # Number of sites
#' K <- 2 # Number of replicates
#' data <- occumbData(
#'     y = array(sample.int(I * J * K), dim = c(I, J, K)),
#'     spec_cov = list(cov1 = rnorm(I)),
#'     site_cov = list(cov2 = rnorm(J),
#'                     cov3 = factor(1:J)),
#'     repl_cov = list(cov4 = matrix(rnorm(J * K), J, K)))
#'
#' \donttest{
#' # Fitting a null model (includes only species-specific intercepts)
#' res0 <- occumb(data = data)
#'
#' # Add species-specific effects of site covariates in occupancy probabilities
#' res1 <- occumb(formula_psi = ~ cov2, data = data)        # Continuous covariate
#' res2 <- occumb(formula_psi = ~ cov3, data = data)        # Categorical covariate
#' res3 <- occumb(formula_psi = ~ cov2 * cov3, data = data) # Interaction
#' # Add species covariate in the three parameters
#' # Note that species covariates are modeled as common effects
#' res4 <- occumb(formula_phi_shared = ~ cov1, data = data)   # phi
#' res5 <- occumb(formula_theta_shared = ~ cov1, data = data) # theta
#' res6 <- occumb(formula_psi_shared = ~ cov1, data = data)   # psi
#' # Add replicate covariates
#' # Note that replicate covariates can only be specified for theta and phi
#' res7 <- occumb(formula_phi = ~ cov4, data = data)   # phi
#' res8 <- occumb(formula_theta = ~ cov4, data = data) # theta
#' # Specify MCMC settings explicitly
#' res9 <- occumb(data = data,
#'                n.chains = 1, n.burnin = 1000, n.thin = 1, n.iter = 2000)
#' res10 <- occumb(data = data, parallel = TRUE, n.cores = 2) # Run MCMC in parallel
#' }
#' @export
occumb <- function(formula_phi = ~ 1,
                   formula_theta = ~ 1,
                   formula_psi = ~ 1,
                   formula_phi_shared = ~ 1,
                   formula_theta_shared = ~ 1,
                   formula_psi_shared = ~ 1,
                   prior_prec = 1E-4,
                   prior_ulim = 1E4,
                   data,
                   n.chains = 4,
                   n.adapt = NULL,
                   n.burnin = 5000,
                   n.thin = 10,
                   n.iter = 15000,
                   parallel = FALSE,
                   engine = c("JAGS", "NIMBLE"),
                   ...) {
  
  # Validate arguments
  engine <- match.arg(engine)
  use_legacy_priors <- !missing(prior_prec) || !missing(prior_ulim)
  check_args_occumb(data, formula_phi, formula_theta, formula_psi,
                    formula_phi_shared, formula_theta_shared,
                    formula_psi_shared, prior_prec, prior_ulim)

  if (use_legacy_priors) {
    .Deprecated(old = "prior_prec and prior_ulim", msg = paste(
      "The arguments 'prior_prec' and 'prior_ulim' are deprecated and will",
      "be removed in a future release. Using the legacy priors for this fit.",
      "Omit both arguments to use the new default priors."
    ))
  } else {
    prior_prec <- 1 / 2^2
    prior_ulim <- NULL
  }

  # Set constants
  const <- set_const(data)

  # Define arguments for the specified model
  margs <- set_modargs(formula_phi,
                       formula_theta,
                       formula_psi,
                       formula_phi_shared,
                       formula_theta_shared,
                       formula_psi_shared,
                       data)

  # Set data list
  dat <- set_data(const, margs, prior_prec, prior_ulim)
  if (engine == "JAGS") dat <- set_data_jags(dat)

  # Set initial values
  inits <- set_inits(const, margs, dat)

  # Set parameters monitored
  params <- set_params_monitored(margs$phi_shared,
                                 margs$theta_shared,
                                 margs$psi_shared)

  if (engine == "JAGS") {
    # Write model file
    model <- tempfile()
    writeLines(write_jags_model(margs$phi, margs$theta, margs$psi,
                                margs$phi_shared,
                                margs$theta_shared,
                                margs$psi_shared,
                                use_legacy_priors = use_legacy_priors), model)
    
    # Run MCMC in JAGS
    fit <- run_jags(dat, inits, params, model,
                    phi_type = margs$phi,
                    n.chains = n.chains,
                    n.adapt  = n.adapt,
                    n.iter   = n.iter,
                    n.burnin = n.burnin,
                    n.thin   = n.thin,
                    parallel = parallel, ...)
  } else { # NIMBLE
    # Write model file
    M_cov <- lapply(margs[c("m_phi", "m_theta", "m_psi")], length)
    M_cov_shared <- margs[c("M_phi_shared", "M_theta_shared", "M_psi_shared")]
    names(M_cov_shared) <- c("M_phi_shared", "M_theta_shared", "M_psi_shared")
    model_code <- write_nimble_model(margs$phi, margs$theta, margs$psi,
                                     margs$phi_shared,
                                     margs$theta_shared,
                                     margs$psi_shared,
                                     M_cov_phi          = M_cov$m_phi,
                                     M_cov_phi_shared   = M_cov_shared$M_phi_shared,
                                     M_cov_theta        = M_cov$m_theta,
                                     M_cov_theta_shared = M_cov_shared$M_theta_shared,
                                     M_cov_psi          = M_cov$m_psi,
                                     M_cov_psi_shared   = M_cov_shared$M_psi_shared,
                                     use_legacy_priors  = use_legacy_priors)
    model_file <- tempfile()
    writeLines(model_code, model_file)

    # Run MCMC in NIMBLE
    fit <- run_nimble(dat, const, inits, params, model_code, model_file,
                      phi_type = margs$phi,
                      n.chains = n.chains,
                      n.adapt  = n.adapt,
                      n.iter   = n.iter,
                      n.burnin = n.burnin,
                      n.thin   = n.thin,
                      parallel = parallel, ...)
  }
  
  # Output
  out <- methods::new(
    "occumbFit", fit = fit, data = data, engine = tolower(engine),
    occumb_args = list(
      formula_phi          = paste(as.character(formula_phi),
                                   collapse = " "),
      formula_theta        = paste(as.character(formula_theta),
                                   collapse = " "),
      formula_psi          = paste(as.character(formula_psi),
                                   collapse = " "),
      formula_phi_shared   = paste(as.character(formula_phi_shared),
                                   collapse = " "),
      formula_theta_shared = paste(as.character(formula_theta_shared),
                                   collapse = " "),
      formula_psi_shared   = paste(as.character(formula_psi_shared),
                                   collapse = " "),
      prior_prec           = prior_prec,
      prior_ulim           = prior_ulim,
      sigma_prior          = if (use_legacy_priors) "uniform" else "half-normal",
      sigma_scale          = if (!use_legacy_priors) 1,
      contrasts            = margs$contrasts
    )
  )
  
  out
}

# Validation for the inputs
check_args_occumb <- function(data,
                              formula_phi,
                              formula_theta,
                              formula_psi,
                              formula_phi_shared,
                              formula_theta_shared,
                              formula_psi_shared,
                              prior_prec,
                              prior_ulim) {
  # Check data
  if (!inherits(data, "occumbData"))
    stop("An occumbData class object is expected for data\n")

  # Check formulas
  formulas <- c("formula_phi",
                "formula_theta",
                "formula_psi",
                "formula_phi_shared",
                "formula_theta_shared",
                "formula_psi_shared")
  bad_formula <- rep(FALSE, 6)
  bad_formula[1] <- !inherits(formula_phi, "formula")
  bad_formula[2] <- !inherits(formula_theta, "formula")
  bad_formula[3] <- !inherits(formula_psi, "formula")
  bad_formula[4] <- !inherits(formula_phi_shared, "formula")
  bad_formula[5] <- !inherits(formula_theta_shared, "formula")
  bad_formula[6] <- !inherits(formula_psi_shared, "formula")
  if (any(bad_formula))
    stop(sprintf("Formula is expected for: %s\n",
                 paste(formulas[bad_formula], collapse = ", ")))

  check_intercept(formula_phi, "phi")
  check_intercept(formula_theta, "theta")
  check_intercept(formula_psi, "psi")
  check_intercept(formula_phi_shared, "phi_shared")
  check_intercept(formula_theta_shared, "theta_shared")
  check_intercept(formula_psi_shared, "psi_shared")

  # Check priors
  if (is.infinite(prior_prec))
    stop("'prior_prec' should have a finite value")
  if (!(prior_prec > 0))
    stop("'prior_prec' should have a positive value")
  if (!(prior_ulim > 0))
    stop("'prior_ulim' should have a positive value")
}

# Extract constants for the model
set_const <- function(data) {
  y <- data@y
  I <- dim(y)[1]              # Number of species
  J <- dim(y)[2]              # Number of sites
  K <- dim(y)[3]              # Number of replicates
  N <- apply(y, c(2, 3), sum) # Sequence depth

  list(y = y, I = I, J = J, K = K, N = N)
}

# Set model-specific arguments
set_modargs <- function(formula_phi,
                        formula_theta,
                        formula_psi,
                        formula_phi_shared,
                        formula_theta_shared,
                        formula_psi_shared,
                        data,
                        saved_contrasts = NULL) {

  check_wrong_terms(data, formula_phi, "phi")
  check_wrong_terms(data, formula_theta, "theta")
  check_wrong_terms(data, formula_psi, "psi")
  check_wrong_terms(data, formula_phi_shared, "phi_shared")
  check_wrong_terms(data, formula_theta_shared, "theta_shared")
  check_wrong_terms(data, formula_psi_shared, "psi_shared")

  phi_shared   <- formula_phi_shared   != ~ 1
  theta_shared <- formula_theta_shared != ~ 1
  psi_shared   <- formula_psi_shared   != ~ 1

  # phi
  list_covs_phi  <- set_covariates(data, formula_phi,
                                   formula_phi_shared, "phi",
                                   saved_contrasts = saved_contrasts$phi)
  cov_phi        <- list_covs_phi$cov
  M_phi          <- list_covs_phi$M
  cov_phi_shared <- list_covs_phi$cov_shared
  M_phi_shared   <- list_covs_phi$M_shared
  type_phi       <- list_covs_phi$type

  # theta
  list_covs_theta  <- set_covariates(data, formula_theta,
                                     formula_theta_shared, "theta",
                                     saved_contrasts = saved_contrasts$theta)
  cov_theta        <- list_covs_theta$cov
  M_theta          <- list_covs_theta$M
  cov_theta_shared <- list_covs_theta$cov_shared
  M_theta_shared   <- list_covs_theta$M_shared
  type_theta       <- list_covs_theta$type

  # psi
  list_covs_psi  <- set_covariates(data, formula_psi,
                                   formula_psi_shared, "psi",
                                   saved_contrasts = saved_contrasts$psi)
  cov_psi        <- list_covs_psi$cov
  M_psi          <- list_covs_psi$M
  cov_psi_shared <- list_covs_psi$cov_shared
  M_psi_shared   <- list_covs_psi$M_shared
  type_psi       <- list_covs_psi$type

  M <- M_phi + M_theta + M_psi    # Order of species effects
  m_phi   <- seq(1, M_phi)
  m_theta <- seq(m_phi[length(m_phi)] + 1, m_phi[length(m_phi)] + M_theta)
  m_psi   <- seq(m_theta[length(m_theta)] + 1, m_theta[length(m_theta)] + M_psi)

  out <- list(phi          = type_phi,
              theta        = type_theta,
              psi          = type_psi,
              phi_shared   = phi_shared,
              theta_shared = theta_shared,
              psi_shared   = psi_shared,
              M            = M,
              cov_phi      = cov_phi,
              cov_theta    = cov_theta,
              cov_psi      = cov_psi,
              m_phi        = m_phi,
              m_theta      = m_theta,
              m_psi        = m_psi,
              contrasts    = list(phi = list_covs_phi$contrasts,
                                  theta = list_covs_theta$contrasts,
                                  psi = list_covs_psi$contrasts))

  if (phi_shared) {
    out$M_phi_shared   <- M_phi_shared
    out$cov_phi_shared <- cov_phi_shared
  }
  if (theta_shared) {
    out$M_theta_shared   <- M_theta_shared
    out$cov_theta_shared <- cov_theta_shared
  }
  if (psi_shared) {
    out$M_psi_shared   <- M_psi_shared
    out$cov_psi_shared <- cov_psi_shared
  }

  out
}

# Auto-generate the data list
set_data <- function(const, margs, prior_prec, prior_ulim) {
  dat <- list(I          = const$I,
              J          = const$J,
              K          = const$K,
              N          = const$N,
              y          = const$y,
              cov_phi    = margs$cov_phi,
              cov_theta  = margs$cov_theta,
              cov_psi    = margs$cov_psi,
              M          = margs$M,
              m_phi      = margs$m_phi,
              m_theta    = margs$m_theta,
              m_psi      = margs$m_psi,
              prior_prec = prior_prec)
  if (!is.null(prior_ulim)) dat$prior_ulim <- prior_ulim

  if (margs$phi_shared) {
    dat$cov_phi_shared <- margs$cov_phi_shared
    dat$M_phi_shared   <- margs$M_phi_shared
  }
  if (margs$theta_shared) {
    dat$cov_theta_shared <- margs$cov_theta_shared
    dat$M_theta_shared   <- margs$M_theta_shared
  }
  if (margs$psi_shared) {
    dat$cov_psi_shared <- margs$cov_psi_shared
    dat$M_psi_shared   <- margs$M_psi_shared
  }

  dat
}

# Auto-generate the initial value function
set_inits <- function(const, margs, dat) {
  eval(parse(text = inits_code(const, margs, dat)))
}

# Auto-generate codes for the initial value function
inits_code <- function(const, margs, dat) {
  out <- c(
           "function() {",
           "    list(z = matrix(1, const$I, const$J),")
  if (!is.null(dat$u)) {
    # JAGS initializes only the unknown entries of a partially observed node.
    out <- c(out, "         u = ifelse(is.na(dat$u), 1, NA_real_),")
  } else {
    out <- c(out, "         u = array(1, dim = c(const$I, const$J, const$K)),")
  }

  if (margs$phi_shared)
    out <- c(out, "         alpha_shared = stats::rnorm(margs$M_phi_shared, sd = 0.1),")
  if (margs$theta_shared)
    out <- c(out, "         beta_shared  = stats::rnorm(margs$M_theta_shared, sd = 0.1),")
  if (margs$psi_shared)
    out <- c(out, "         gamma_shared = stats::rnorm(margs$M_psi_shared, sd = 0.1),")

  out <- c(out,
           "         spec_eff = matrix(stats::rnorm(const$I * margs$M, sd = 0.1),",
           "                           const$I, margs$M),",
           "         Mu       = stats::rnorm(margs$M, sd = 0.1),")

  if (is.null(dat$prior_ulim)) {
    out <- c(out,
             "         sigma    = stats::rlnorm(margs$M, sdlog = 0.1),")
  } else if (dat$prior_ulim > 10) {
    out <- c(out,
             "         sigma    = stats::rnorm(margs$M, mean = 1, sd = 0.1),")
  } else {
    out <- c(out,
             sprintf("         sigma    = stats::runif(margs$M, min = 0, max = %s),",
                     dat$prior_ulim))
  }
  out <- c(out,
           "         rho_partial_unit = {x <- matrix(NA, margs$M - 1, margs$M); x[upper.tri(x)] <- 0.5; x})")

  out <- c(out, "}")

  out
}

# Auto-generate the list of parameters monitored
set_params_monitored <- function(phi_shared, theta_shared, psi_shared) {
  params <- c("Mu", "sigma", "rho", "alpha", "beta", "gamma")

  if (phi_shared)
    params <- c(params, "alpha_shared")
  if (theta_shared)
    params <- c(params, "beta_shared")
  if (psi_shared)
    params <- c(params, "gamma_shared")

  params <- c(params, c("phi", "theta", "psi", "z", "pi"))

  params
}

# Positive reads fix u at one, retaining the Bernoulli likelihood for detection.
set_data_jags <- function(dat) {
  dat$u <- observed_u(dat$y)
  dat$logC <- lgamma(dat$N + 1) - colSums(lgamma(dat$y + 1))
  dat$dummy <- matrix(0, dat$J, dat$K)
  dat
}

run_jags <- function(dat, inits, params, model, phi_type, ...,
                     DIC = FALSE, codaOnly = FALSE) {
  if (isTRUE(DIC)) {
    warning("DIC is not calculated by occumb(). Ignoring DIC = TRUE.",
            call. = FALSE)
  }
  monitors <- marginal_monitors(params)
  # Defer full statistics until the public samples include pi instead of u.
  fit <- jagsUI::jags(dat, inits, monitors, model, ..., DIC = FALSE,
                      codaOnly = monitors)
  if (!inherits(fit, "jagsUI")) stop("Incomplete JAGS output.", call. = FALSE)
  # Release the raw draws of u before constructing the public arrays.
  fit$sims.list <- list()
  seeds <- sample.int(.Machine$integer.max, length(fit$samples))
  fit$samples <- restore_pi_samples(fit$samples, dat$y, phi_type, seeds,
                                    fixed_u = TRUE, cov_phi = dat$cov_phi,
                                    cov_phi_shared = dat$cov_phi_shared)
  output <- process_output(fit$samples, coda_only = codaOnly, DIC = FALSE,
                           quiet = TRUE)
  if (is.null(output)) stop("Failed to summarize JAGS samples.", call. = FALSE)
  fit[names(output)] <- output
  fit$parameters <- params
  fit$mcmc.info$end.values <- fit$samples[nrow(fit$samples[[1]]), ]
  fit
}

# JAGS and NIMBLE use different syntax for a normal truncated at zero.
write_sigma_prior <- function(engine, use_legacy_priors) {
  distribution <- if (use_legacy_priors) {
    "dunif(0, prior_ulim)"
  } else {
    switch(engine,
           JAGS = "dnorm(0, 1) T(0, )",
           NIMBLE = "T(dnorm(0, tau = 1), 0, )")
  }
  c("    for (m in 1:M) {",
    paste("        sigma[m] ~", distribution),
    "    }", "")
}

# Auto-generate JAGS model code
write_jags_model <- function(phi, theta, psi,
                             phi_shared, theta_shared, psi_shared,
                             use_dloglik = rjags::jags.version() >= "5",
                             use_legacy_priors = FALSE) {

  model <- readLines(system.file("jags",
                                 "occumb_template1.jags",
                                 package = "occumb"))

  phi_node <- switch(as.character(phi), i = "phi[i]", ij = "phi[i, j]",
                     ijk = "phi[i, j, k]")
  model <- c(model, sprintf("                a[i, j, k] <- %s", phi_node))

  model <- c(model,
             readLines(system.file("jags",
                                   "occumb_template2.jags",
                                   package = "occumb")))
  if (!use_dloglik) {
    # For a zero observation the Poisson log likelihood is LL minus one.
    model <- sub("dloglik(LL[j, k])", "dpois(1 - LL[j, k])", model, fixed = TRUE)
  }

  if (theta == "i")
    model <- c(model,
               "                u[i, j, k] ~ dbern(z[i, j] * theta[i])")
  if (theta == "ij")
    model <- c(model,
               "                u[i, j, k] ~ dbern(z[i, j] * theta[i, j])")
  if (theta == "ijk")
    model <- c(model,
               "                u[i, j, k] ~ dbern(z[i, j] * theta[i, j, k])")

  model <- c(model,
             readLines(system.file("jags",
                                   "occumb_template3.jags",
                                   package = "occumb")))

  if (psi == "i")
    model <- c(model,
               "            z[i, j] ~ dbern(psi[i])")
  if (psi == "ij")
    model <- c(model,
               "            z[i, j] ~ dbern(psi[i, j])")

  model <- c(model,
             readLines(system.file("jags",
                                   "occumb_template4.jags",
                                   package = "occumb")))

  if (phi_shared) {
    if (phi == "i")
      model <- c(model,
                 "        log(phi[i]) <- inprod(alpha[i, ], cov_phi[]) + inprod(alpha_shared[], cov_phi_shared[i, ])")
    if (phi == "ij")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            log(phi[i, j]) <- inprod(alpha[i, ], cov_phi[j, ]) + inprod(alpha_shared[], cov_phi_shared[i, j, ])",
                 "        }")
    if (phi == "ijk")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            for (k in 1:K) {",
                 "                log(phi[i, j, k]) <- inprod(alpha[i, ], cov_phi[j, k, ]) + inprod(alpha_shared[], cov_phi_shared[i, j, k, ])",
                 "            }",
                 "        }")
  } else {
    if (phi == "i")
      model <- c(model,
                 "        log(phi[i]) <- inprod(alpha[i, ], cov_phi[])")
    if (phi == "ij")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            log(phi[i, j]) <- inprod(alpha[i, ], cov_phi[j, ])",
                 "        }")
    if (phi == "ijk")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            for (k in 1:K) {",
                 "                log(phi[i, j, k]) <- inprod(alpha[i, ], cov_phi[j, k, ])",
                 "            }",
                 "        }")
  }

  if (theta_shared) {
    if (theta == "i")
      model <- c(model,
                 "        logit(theta[i]) <- inprod(beta[i, ], cov_theta[]) + inprod(beta_shared[], cov_theta_shared[i, ])")
    if (theta == "ij")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            logit(theta[i, j]) <- inprod(beta[i, ], cov_theta[j, ]) + inprod(beta_shared[], cov_theta_shared[i, j, ])",
                 "        }")
    if (theta == "ijk")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            for (k in 1:K) {",
                 "                logit(theta[i, j, k]) <- inprod(beta[i, ], cov_theta[j, k, ]) + inprod(beta_shared[], cov_theta_shared[i, j, k, ])",
                 "            }",
                 "        }")
  } else {
    if (theta == "i")
      model <- c(model,
                 "        logit(theta[i]) <- inprod(beta[i, ], cov_theta[])")
    if (theta == "ij")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            logit(theta[i, j]) <- inprod(beta[i, ], cov_theta[j, ])",
                 "        }")
    if (theta == "ijk")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            for (k in 1:K) {",
                 "                logit(theta[i, j, k]) <- inprod(beta[i, ], cov_theta[j, k, ])",
                 "            }",
                 "        }")
  }

  if (psi_shared) {
    if (psi == "i")
      model <- c(model,
                 "        logit(psi[i]) <- inprod(gamma[i, ], cov_psi[]) + inprod(gamma_shared[], cov_psi_shared[i, ])")
    if (psi == "ij")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            logit(psi[i, j]) <- inprod(gamma[i, ], cov_psi[j, ]) + inprod(gamma_shared[], cov_psi_shared[i, j, ])",
                 "        }")
  } else {
    if (psi == "i")
      model <- c(model,
                 "        logit(psi[i]) <- inprod(gamma[i, ], cov_psi[])")
    if (psi == "ij")
      model <- c(model,
                 "        for (j in 1:J) {",
                 "            logit(psi[i, j]) <- inprod(gamma[i, ], cov_psi[j, ])",
                 "        }")
  }

  model <- c(model,
             readLines(system.file("jags",
                                   "occumb_template5.jags",
                                   package = "occumb")),
             write_sigma_prior("JAGS", use_legacy_priors))

  if (phi_shared)
    model <- c(model,
               "    for (m in 1:M_phi_shared) {",
               "        alpha_shared[m] ~ dnorm(0, prior_prec)",
               "    }")
  if (theta_shared)
    model <- c(model,
               "    for (m in 1:M_theta_shared) {",
               "        beta_shared[m] ~ dnorm(0, prior_prec)",
               "    }")
  if (psi_shared)
    model <- c(model,
               "    for (m in 1:M_psi_shared) {",
               "        gamma_shared[m] ~ dnorm(0, prior_prec)",
               "    }")

  model <- c(model, "}", "")

  model
}


# Auxiliary functions for set_modargs() ----------------------------------------
set_psi <- function(formula_psi, formula_psi_shared, data) {
  shared_main_effects <- all.vars(formula_psi_shared)

  if (formula_psi == ~ 1) {
    if (is.null(shared_main_effects)) {
      psi <- "i"
    } else if (any(shared_main_effects %in% names(data@site_cov))) {
      psi <- "ij"
    } else {
      psi <- "i"
    }
  } else {
    psi <- "ij"
  }

  psi
}

set_phi_theta <- function(formula, formula_shared, data) {
  m_eff  <- all.vars(formula)
  sm_eff <- all.vars(formula_shared)

  if (any(c(m_eff, sm_eff) %in% names(data@repl_cov))) {
    out <- "ijk"
  } else {
    if (formula == ~ 1) {
      if (is.null(sm_eff)) {
        out <- "i"
      } else if (any(sm_eff %in% names(data@site_cov))) {
        out <- "ij"
      } else {
        out <- "i"
      }
    } else {
      out <- "ij"
    }
  }

  out
}

check_intercept <- function(formula, type) {
  if ("." %in% all.vars(formula)) return()
  if (!has_intercept(formula))
    stop(sprintf("No intercept in formula_%s: remove 0 or -1 from the formula\n",
                 type))
}

has_intercept <- function(formula) {
  as.logical(attributes(stats::terms(formula))$intercept)
}

check_wrong_terms <- function(data, formula, type) {

  type <- match.arg(type, c("phi", "phi_shared",
                            "theta", "theta_shared",
                            "psi", "psi_shared"))

  vars <- all.vars(formula)

  if ("." %in% vars)
    stop(sprintf("'.' cannot be used to specify covariates (formula_%s)", type))

  correct_terms <- if (type == "phi" || type == "theta") {
    c(names(data@site_cov), names(data@repl_cov))
  } else if (type == "psi") {
    names(data@site_cov)
  } else if (type == "phi_shared" || type == "theta_shared") {
    c(names(data@spec_cov), names(data@site_cov), names(data@repl_cov))
  } else if (type == "psi_shared") {
    c(names(data@spec_cov), names(data@site_cov))
  }

  wrong_terms <- vars %!in% correct_terms

  if (any(wrong_terms)) {
    if (type == "phi")
      stop(sprintf("Unexpected terms in formula_%s: %s
Make sure they are included in either 'site_cov' or 'repl_cov'.

For details on covariate specification in occumb(), see: https://fukayak.github.io/occumb/articles/model_specification.html#covariate-modeling-of-psi-theta-and-phi\n",
                   type,
                   knitr::combine_words(vars[wrong_terms], and = "")))
    if (type == "theta")
      stop(sprintf("Unexpected terms in formula_%s: %s
Make sure they are included in either 'site_cov' or 'repl_cov'.

For details on covariate specification in occumb(), see: https://fukayak.github.io/occumb/articles/model_specification.html#covariate-modeling-of-psi-theta-and-phi\n",
                   type,
                   knitr::combine_words(vars[wrong_terms], and = "")))
    if (type == "psi")
      stop(sprintf("Unexpected terms in formula_%s: %s
Make sure they are included in 'site_cov'.

For details on covariate specification in occumb(), see: https://fukayak.github.io/occumb/articles/model_specification.html#covariate-modeling-of-psi-theta-and-phi\n",
                   type,
                   knitr::combine_words(vars[wrong_terms], and = "")))
    if (type == "phi_shared")
      stop(sprintf("Unexpected terms in formula_%s: %s
Make sure they are included in either 'spec_cov', 'site_cov', or 'repl_cov'.

For details on covariate specification in occumb(), see: https://fukayak.github.io/occumb/articles/model_specification.html#covariate-modeling-of-psi-theta-and-phi\n",
                   type,
                   knitr::combine_words(vars[wrong_terms], and = "")))
    if (type == "theta_shared")
      stop(sprintf("Unexpected terms in formula_%s: %s
Make sure they are included in either 'spec_cov', 'site_cov', or 'repl_cov'.

For details on covariate specification in occumb(), see: https://fukayak.github.io/occumb/articles/model_specification.html#covariate-modeling-of-psi-theta-and-phi\n",
                   type,
                   knitr::combine_words(vars[wrong_terms], and = "")))
    if (type == "psi_shared")
      stop(sprintf("Unexpected terms in formula_%s: %s
Make sure they are included in either 'spec_cov' or 'site_cov'.

For details on covariate specification in occumb(), see: https://fukayak.github.io/occumb/articles/model_specification.html#covariate-modeling-of-psi-theta-and-phi\n",
                   type,
                   knitr::combine_words(vars[wrong_terms], and = "")))
  }
}

stop_invalid_design <- function(formula_name, reason, is_newdata) {
  if (is_newdata) {
    source <- "'newdata'"
    advice <- "Check 'newdata' and repeat the prediction."
  } else {
    source <- "the training data"
    advice <- "Check the formula and training data, then refit the model."
  }
  stop(sprintf("Invalid model matrix for %s with %s: %s. %s",
               formula_name, source, reason, advice), call. = FALSE)
}

build_model_frame <- function(formula, data, formula_name, xlev = NULL,
                              is_newdata = FALSE) {
  # Give missing values from formula evaluation the same context as matrix errors.
  fail_on_missing <- function(frame) {
    tryCatch(stats::na.fail(frame), error = function(e) {
      stop_invalid_design(formula_name, "the formula produced missing values (NA or NaN)",
                          is_newdata)
    })
  }
  stats::model.frame(formula, data = data, na.action = fail_on_missing, xlev = xlev)
}

build_model_matrix <- function(terms, frame, saved_contrasts = NULL) {
  # Ignoring a contrast here could change the meaning of fitted coefficients.
  unused_contrasts <- setdiff(names(saved_contrasts), names(frame))
  if (length(unused_contrasts) > 0L) {
    stop(sprintf(
      "Saved contrasts refer to variables absent from the model frame: %s",
      paste(unused_contrasts, collapse = ", ")
    ), call. = FALSE)
  }

  tryCatch(
    stats::model.matrix(terms, data = frame, contrasts.arg = saved_contrasts),
    warning = function(w) stop(conditionMessage(w), call. = FALSE)
  )
}

append_covariates <- function(training_covariates, new_covariates) {
  append_values <- function(training, new) {
    if (!is.factor(training)) return(c(training, new))
    # c() converts factors to integers in R < 4.1.
    factor(c(as.character(training), as.character(new)), levels = levels(training),
           exclude = NULL)
  }
  Map(append_values, training_covariates[names(new_covariates)], new_covariates)
}

build_prediction_matrix <- function(training_frame, list_cov, training_covariates, formula_name,
                                    saved_contrasts = NULL) {
  # The terms from the fitted frame retain the parameters of scale(), poly(), etc.
  training_terms <- stats::terms(training_frame)
  training_levels <- stats::.getXlevels(training_terms, training_frame)

  # Older fits rely on the training factors and the current contrasts option.
  if (is.null(saved_contrasts)) {
    training_matrix <- build_model_matrix(training_terms, training_frame)
    saved_contrasts <- attr(training_matrix, "contrasts")
  }

  # model.frame() applies xlev after evaluating terms such as as.integer(h).
  # Rebuilding the factors first also drops any contrasts supplied in newdata.
  for (name in names(list_cov)) {
    if (is.factor(list_cov[[name]])) {
      list_cov[[name]] <- factor(list_cov[[name]],
                                 levels = levels(training_covariates[[name]]),
                                 exclude = NULL)
    }
  }

  # Characters carry no levels, so terms such as factor(h) need the training
  # values. Putting them first also keeps levels based on order of appearance.
  used_covariates <- training_covariates[all.vars(training_terms)]
  uses_character <- any(vapply(used_covariates, is.character, logical(1)))
  if (uses_character) {
    list_cov <- append_covariates(training_covariates, list_cov)
  }

  prediction_frame <- withCallingHandlers(
    build_model_frame(training_terms, list_cov, formula_name,
                      xlev = training_levels, is_newdata = TRUE),
    warning = function(w) {
      # xlev drops contrasts set by C(). Only silence warnings for terms
      # whose contrasts will be restored by model.matrix() below.
      restored <- intersect(names(training_levels), names(saved_contrasts))
      messages <- gettextf("contrasts dropped from factor %s", restored, domain = "R-stats")
      if (is.null(conditionCall(w)) && conditionMessage(w) %in% messages) {
        invokeRestart("muffleWarning")
      }
    }
  )
  out <- build_model_matrix(training_terms, prediction_frame, saved_contrasts)

  if (uses_character) {
    # Subsetting the matrix drops its contrasts attribute.
    matrix_contrasts <- attr(out, "contrasts")
    out <- out[-seq_len(nrow(training_frame)), , drop = FALSE]
    attr(out, "contrasts") <- matrix_contrasts
  }

  out
}

set_design_matrix <- function(formula, list_cov, formula_name, omit_intercept = FALSE,
                              training_covariates = NULL, saved_contrasts = NULL) {

  if (formula == ~ 1) return(invisible())

  # Warnings from the training data remain errors, including when rebuilding a fit.
  training <- if (is.null(training_covariates)) list_cov else training_covariates
  training_frame <- tryCatch(
    build_model_frame(formula, training, formula_name),
    warning = function(w) {
      formula_terms <- attr(stats::terms(formula), "variables")
      invalid <- vapply(formula_terms, function(term) {
        is.call(term) && identical(term[[1]], quote(poly)) &&
          any(vapply(training[all.vars(term)], is.character, logical(1)))
      }, logical(1))
      if (any(invalid)) {
        stop(
          sprintf(
            "Numerical operations on character covariates '%s': make sure to avoid using operations like `poly` on characters\n",
            sapply(formula_terms, all.vars)[invalid]
          ),
          call. = FALSE
        )
      }
      stop(conditionMessage(w), call. = FALSE)
    }
  )
  out <- if (is.null(training_covariates)) {
    build_model_matrix(stats::terms(training_frame), training_frame, saved_contrasts)
  } else {
    build_prediction_matrix(training_frame, list_cov, training_covariates, formula_name,
                            saved_contrasts)
  }

  if (omit_intercept) {
    # Subsetting the shared design matrix drops its contrasts attribute.
    matrix_contrasts <- attr(out, "contrasts")
    out <- out[, colnames(out) != "(Intercept)", drop = FALSE]
    attr(out, "contrasts") <- matrix_contrasts
  }

  out
}

set_covariates <- function(data, formula, formula_shared, param,
                           training_data = NULL, saved_contrasts = NULL) {
  param <- match.arg(param, c("phi", "theta", "psi"))
  type <- if (param == "psi") {
    set_psi(formula, formula_shared, data)
  } else {
    set_phi_theta(formula, formula_shared, data)
  }
  dimensions <- switch(type,
                       i = dim(data@y)[1],
                       ij = dim(data@y)[1:2],
                       ijk = dim(data@y))

  reshape_matrix <- function(design, dimensions, formula_name) {
    # array() silently recycles or truncates values if the row count is wrong.
    expected_rows <- prod(dimensions)
    if (nrow(design) != expected_rows) {
      reason <- sprintf("expected %d rows but got %d", expected_rows, nrow(design))
      stop_invalid_design(formula_name, reason, !is.null(training_data))
    }
    if (!all(is.finite(design))) {
      stop_invalid_design(formula_name, "the matrix contains non-finite values",
                          !is.null(training_data))
    }
    values <- array(design, dim = c(dimensions, ncol(design)))
    dimnames(values)[[length(dimensions) + 1L]] <- colnames(design)
    values
  }

  build_matrix <- function(formula, shared) {
    # Expand the training rows exactly as in fitting, including repeated values.
    training_covariates <- if (!is.null(training_data)) {
      get_list_cov(training_data, type, shared)
    }
    effect_contrasts <- if (shared) saved_contrasts$shared else saved_contrasts$species
    formula_name <- paste0("formula_", param, if (shared) "_shared")
    design <- set_design_matrix(formula, get_list_cov(data, type, shared), formula_name,
                                omit_intercept = shared,
                                training_covariates = training_covariates,
                                saved_contrasts = effect_contrasts)
    # Species-specific coefficients already carry the species dimension.
    shape <- if (shared) dimensions else dimensions[-1]
    list(cov = reshape_matrix(design, shape, formula_name),
         M = ncol(design), contrasts = attr(design, "contrasts"))
  }

  species <- if (formula == ~ 1) {
    cov <- if (type == "i") 1 else array(1, c(dimensions[-1], 1L))
    list(cov = cov, M = 1, contrasts = NULL)
  } else {
    build_matrix(formula, shared = FALSE)
  }
  shared <- if (formula_shared != ~ 1) {
    build_matrix(formula_shared, shared = TRUE)
  }

  list(cov = species$cov, M = species$M, cov_shared = shared$cov, M_shared = shared$M,
       type = type, contrasts = list(species = species$contrasts, shared = shared$contrasts))
}

get_list_cov <- function(data, type, shared = FALSE) {
  type <- match.arg(type, c("i", "ij", "ijk"))
  out <- list()

  if (!shared && type == "ij") {
    for (n in seq_along(names(data@site_cov))) {
      eval(parse(text = sprintf("out$%s <- data@site_cov[[%s]]",
                                names(data@site_cov)[n], n)))
    }
  }

  if (!shared && type == "ijk") {
    for (n in seq_along(names(data@site_cov))) {
      eval(parse(text = sprintf("out$%s <- rep(data@site_cov[[%s]], dim(data@y)[3])",
                                names(data@site_cov)[n], n)))
    }
    for (n in seq_along(names(data@repl_cov))) {
      eval(parse(text = sprintf("out$%s <- c(data@repl_cov[[%s]])",
                                names(data@repl_cov)[n], n)))
    }
  }

  if (shared && type == "i") {
    for (n in seq_along(names(data@spec_cov))) {
      eval(parse(text = sprintf("out$%s <- data@spec_cov[[%s]]",
                                names(data@spec_cov)[n], n)))
    }
  }

  if (shared && type == "ij") {
    for (n in seq_along(names(data@spec_cov))) {
      eval(parse(text = sprintf("out$%s <- rep(data@spec_cov[[%s]], dim(data@y)[2])",
                                names(data@spec_cov)[n], n)))
    }
    for (n in seq_along(names(data@site_cov))) {
      eval(parse(text = sprintf("out$%s <- rep(data@site_cov[[%s]], each = dim(data@y)[1])",
                                names(data@site_cov)[n], n)))
    }
  }

  if (shared && type == "ijk") {
    for (n in seq_along(names(data@spec_cov))) {
      eval(parse(text = sprintf("out$%s <- rep(rep(data@spec_cov[[%s]], dim(data@y)[2]), dim(data@y)[3])",
                                names(data@spec_cov)[n], n)))
    }
    for (n in seq_along(names(data@site_cov))) {
      eval(parse(text = sprintf("out$%s <- rep(rep(data@site_cov[[%s]], each = dim(data@y)[1]), dim(data@y)[3])",
                                names(data@site_cov)[n], n)))
    }
    for (n in seq_along(names(data@repl_cov))) {
      eval(parse(text = sprintf("out$%s <- rep(data@repl_cov[[%s]], each = dim(data@y)[1])",
                                names(data@repl_cov)[n], n)))
    }
  }

  return(out)
}


# -----------------------------------------------------------------------------


# Getter ----------------------------------------------------------------------
get_data <- function(occumbFit, variable) {
  eval(parse(text = paste0("occumbFit@data@", variable)))
}
get_modargs <- function(occumbFit) {
  set_modargs(stats::as.formula(occumbFit@occumb_args$formula_phi),
              stats::as.formula(occumbFit@occumb_args$formula_theta),
              stats::as.formula(occumbFit@occumb_args$formula_psi),
              stats::as.formula(occumbFit@occumb_args$formula_phi_shared),
              stats::as.formula(occumbFit@occumb_args$formula_theta_shared),
              stats::as.formula(occumbFit@occumb_args$formula_psi_shared),
              occumbFit@data, saved_contrasts = occumbFit@occumb_args$contrasts)
}
get_covariates <- function(occumbFit, parameter, data = occumbFit@data,
                           training_data = NULL) {
  args <- occumbFit@occumb_args
  set_covariates(data,
                 stats::as.formula(args[[paste0("formula_", parameter)]]),
                 stats::as.formula(args[[paste0("formula_", parameter, "_shared")]]),
                 parameter, training_data = training_data,
                 saved_contrasts = args$contrasts[[parameter]])
}
# -----------------------------------------------------------------------------
