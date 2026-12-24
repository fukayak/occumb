# Run from the package root with the development version installed.
# tests/testthat/fixtures/legacy.rda preserves the pre-marginalization
# R/sysdata.rda for backward compatibility tests.
library(occumb)

set.seed(1)
### Test data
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

internal_fit <- occumb(
  data = data,
  n.chains = 1, n.burnin = 10, n.thin = 1, n.iter = 20,
  verbose = FALSE
)

gof_ft <- gof(internal_fit, plot = FALSE)

internal_fit_nimble <- occumb(
  data = data,
  n.chains = 1, n.burnin = 10, n.thin = 1, n.iter = 20,
  engine = "NIMBLE", seed = 1, verbose = FALSE
)

save(internal_fit, internal_fit_nimble, gof_ft, file = "R/sysdata.rda",
     compress = "xz", version = 2)
