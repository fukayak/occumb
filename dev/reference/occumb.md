# Model-fitting function.

`occumb()` fits the community site-occupancy model for eDNA
metabarcoding (Fukaya et al. 2022) and returns a model-fit object
containing posterior samples.

## Usage

``` r
occumb(
  formula_phi = ~1,
  formula_theta = ~1,
  formula_psi = ~1,
  formula_phi_shared = ~1,
  formula_theta_shared = ~1,
  formula_psi_shared = ~1,
  prior_prec = 1e-04,
  prior_ulim = 10000,
  data,
  n.chains = 4,
  n.adapt = NULL,
  n.burnin = 5000,
  n.thin = 10,
  n.iter = 15000,
  parallel = FALSE,
  engine = c("JAGS", "NIMBLE"),
  ...
)
```

## Arguments

- formula_phi:

  A right-hand side formula describing species-specific effects of
  sequence relative dominance (\\\phi\\).

- formula_theta:

  A right-hand side formula describing species-specific effects of
  sequence capture probability (\\\theta\\).

- formula_psi:

  A right-hand side formula describing species-specific effects of
  occupancy probability (\\\psi\\).

- formula_phi_shared:

  A right-hand side formula describing effects of sequence relative
  dominance (\\\phi\\) that are common across species. The intercept
  term is ignored (see Details).

- formula_theta_shared:

  A right-hand side formula describing effects of sequence capture
  probability (\\\theta\\) that are common across species. The intercept
  term is ignored (see Details).

- formula_psi_shared:

  A right-hand side formula describing effects of occupancy probability
  (\\\psi\\) that are common across species. The intercept term is
  ignored (see Details).

- prior_prec:

  Deprecated. Precision of the legacy normal priors. Omit both prior
  arguments to use the current defaults.

- prior_ulim:

  Deprecated. Upper bound of the legacy uniform priors. See Details for
  the effect of specifying either argument.

- data:

  A dataset supplied as an
  [`occumbData`](https://fukayak.github.io/occumb/dev/reference/occumbData.md)
  class object.

- n.chains:

  Number of Markov chains to run.

- n.adapt:

  Number of iterations to run in the JAGS adaptive phase. Ignored when
  `engine = "NIMBLE"`.

- n.burnin:

  Number of iterations at the beginning of the chain to discard.

- n.thin:

  Thinning rate. Must be a positive integer.

- n.iter:

  Total number of iterations per chain (including burn-in).

- parallel:

  If `TRUE`, use separate R worker processes to run MCMC chains in
  parallel. With `engine = "JAGS"`, chains may also run in parallel when
  `parallel = FALSE` (see Details).

- engine:

  Character string specifying the MCMC backend used for model fitting.
  Either `"JAGS"` (default; via
  [`jags()`](https://kenkellner.com/jagsUI/reference/jags.html)) or
  `"NIMBLE"` (via the nimble package).

- ...:

  Additional arguments passed to the MCMC engine function. When
  `engine = "JAGS"`, these are passed to
  [`jags()`](https://kenkellner.com/jagsUI/reference/jags.html). The
  `n.cores` argument is effective only when `parallel = TRUE`. DIC is
  not calculated. If `DIC = TRUE` is supplied, `occumb()` issues a
  warning and ignores the argument. When `engine = "NIMBLE"`, the
  following arguments are accepted:

  `n.cores`

  :   The number of cores used when `parallel = TRUE`. Defaults to
      `parallel::detectCores() - 1` (minimum 1), capped at `n.chains`.

  `seed`

  :   Random seed control for MCMC chains. If `TRUE`, chain \\i\\ is
      seeded with \\i\\. If a single number, chain \\i\\ is seeded with
      `seed + i - 1`. If a numeric vector of length `n.chains`, each
      element is used as the seed for the corresponding chain. If
      omitted, a seed is drawn for each chain from R's current random
      number stream. With `FALSE`, `set.seed(NULL)` is called before
      drawing the seeds.

  `store.data`

  :   Logical; if `TRUE`, store the input data and initial values in the
      returned object. Defaults to `FALSE`.

  `verbose`

  :   Logical; controls NIMBLE's verbosity. If unspecified (default),
      NIMBLE's own default settings are used.

## Value

An S4 object of the `occumbFit` class containing the results of the
model fitting and the supplied dataset.

## Details

`occumb()` allows the fitting of a range of community site occupancy
models, including covariates at different levels of the data generation
process. The most general form of the model can be written as follows
(the notation follows that of the original article; see Fukaya et al.
(2022) or [the package
vignette](https://fukayak.github.io/occumb/articles/model_specification.html)).

Sequence read counts: \$\$(y\_{1jk}, ..., y\_{Ijk}) \sim
\textrm{Multinomial}((\pi\_{1jk}, ..., \pi\_{Ijk}), N\_{jk}),\$\$
\$\$\pi\_{ijk} = \frac{u\_{ijk}r\_{ijk}}{\sum_m u\_{mjk}r\_{mjk}},\$\$

Relative frequency of species sequences: \$\$r\_{ijk} \sim
\textrm{Gamma}(\phi\_{ijk}, 1),\$\$

Capture of species sequences: \$\$u\_{ijk} \sim
\textrm{Bernoulli}(z\_{ij}\theta\_{ijk}),\$\$

Site occupancy of species: \$\$z\_{ij} \sim
\textrm{Bernoulli}(\psi\_{ij}),\$\$ where the variations of \\\phi\\,
\\\theta\\, and \\\psi\\ are modeled by specifying model formulas in
`formula_phi`, `formula_theta`, `formula_psi`, `formula_phi_shared`,
`formula_theta_shared`, and `formula_psi_shared.` Each parameter may
have species-specific effects and effects that are common across
species, where the former is specified by `formula_phi`,
`formula_theta`, and `formula_psi`, whereas `formula_phi_shared`,
`formula_theta_shared`, and `formula_psi_shared` specify the latter. As
species-specific intercepts are specified by default, the intercept
terms in `formula_phi_shared`, `formula_theta_shared`, and
`formula_psi_shared` are always ignored. Covariate terms must be found
in the names of the list elements stored in the `spec_cov`, `site_cov`,
or `repl_cov` slots in the dataset object provided with the `data`
argument. Covariates are modeled using the log link function for
\\\phi\\ and logit link function for \\\theta\\ and \\\psi.\\

When both prior arguments are omitted, `occumb()` uses its default prior
distributions. Specifically, each community mean (`Mu`) and shared
effect has a normal prior with mean 0 and standard deviation 2. Each
between-species standard deviation (`sigma`) has a half-normal prior
with scale 1. These priors apply to intercepts and slopes for all three
parameters on their respective link scales. Both engines use an LKJ(1)
prior on the correlation matrix (Lewandowski et al. 2009), uniform over
all positive definite correlation matrices.

The prior on a slope refers to a one-unit change in its covariate.
Consider centering and scaling continuous covariates before calling
[`occumbData()`](https://fukayak.github.io/occumb/dev/reference/occumbData.md).
Use the same means and standard deviations when preparing new data for
prediction.

If you supply `prior_prec` or `prior_ulim`, `occumb()` issues a
deprecation warning and uses the legacy priors. Community means and
shared effects then have normal priors with precision `prior_prec`
(inverse variance), and each between-species standard deviation
(`sigma`) has a uniform prior from 0 to `prior_ulim`. Both engines
retain the LKJ(1) prior on the correlation matrix. In this legacy mode,
an omitted argument takes the value shown in the function signature. To
use the former defaults for these arguments, specify `prior_prec = 1e-4`
and `prior_ulim = 1e4`. Both arguments will be removed in a future
release.

See [the package
vignette](https://fukayak.github.io/occumb/articles/model_specification.html)
for details on the model specifications in `occumb()`.

The `data` argument requires a dataset object to be generated using
[`occumbData()`](https://fukayak.github.io/occumb/dev/reference/occumbData.md).

The model is fit using the
[`jags()`](https://kenkellner.com/jagsUI/reference/jags.html) function
of the [jagsUI](https://cran.r-project.org/package=jagsUI) package (when
`engine = “JAGS”`) or the
[nimble](https://cran.r-project.org/package=nimble) package (when
`engine = “NIMBLE”`), where Markov chain Monte Carlo (MCMC) methods are
used to obtain posterior samples of the parameters and latent variables.
A set of random initial values is used to perform an MCMC run.

Both engines integrate out the latent gamma variable \\r\\ using a
Dirichlet-multinomial likelihood. For each saved draw, \\\pi\\ is
sampled from its conditional posterior given \\\phi\\, \\u\\ and the
observed counts. If a replicate has zero total reads and no species is
captured in a given draw, the cell probabilities are undefined. In this
case, `occumb()` stores a vector of zeros for \\\pi\\.

With `engine = "JAGS"` and `parallel = FALSE` (the default), all chains
are run in a single R process. With JAGS 4, chains are updated
sequentially. With JAGS 5, however, if your JAGS build supports multiple
threads, it can update chains in parallel using one thread per chain,
even when `parallel = FALSE` and `n.cores = 1`. Therefore, with JAGS 5,
users need to take the parallel execution of chains into account when
fitting multiple models in parallel or working with a limited number of
CPU cores.

The jagsUI package provides a
[method](https://kenkellner.com/jagsUI/reference/update.html) for the
[`stats::update()`](https://rdrr.io/r/stats/update.html) generic
function. However, updating models fitted with `occumb()` is not
supported. Applying [`update()`](https://rdrr.io/r/stats/update.html) to
the underlying jagsUI object bypasses the reconstruction of posterior
samples of `pi` required by
[`gof()`](https://fukayak.github.io/occumb/dev/reference/gof.md). To
obtain additional posterior samples, refit the model with `occumb()`
using a larger value of `n.iter`.

## References

K. Fukaya, N. I. Kondo, S. S. Matsuzaki and T. Kadoya (2022)
Multispecies site occupancy modelling and study design for spatially
replicated environmental DNA metabarcoding. *Methods in Ecology and
Evolution* **13**:183–193.
[doi:10.1111/2041-210X.13732](https://doi.org/10.1111/2041-210X.13732)

D. Lewandowski, D. Kurowicka and H. Joe (2009) Generating random
correlation matrices based on vines and extended onion method. *Journal
of Multivariate Analysis* **100**:1989–2001.
[doi:10.1016/j.jmva.2009.04.008](https://doi.org/10.1016/j.jmva.2009.04.008)

## Examples

``` r
# Generate the smallest random dataset (2 species * 2 sites * 2 reps)
I <- 2 # Number of species
J <- 2 # Number of sites
K <- 2 # Number of replicates
data <- occumbData(
    y = array(sample.int(I * J * K), dim = c(I, J, K)),
    spec_cov = list(cov1 = rnorm(I)),
    site_cov = list(cov2 = rnorm(J),
                    cov3 = factor(1:J)),
    repl_cov = list(cov4 = matrix(rnorm(J * K), J, K)))

# \donttest{
# Fitting a null model (includes only species-specific intercepts)
res0 <- occumb(data = data)
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 19
#>    Total graph size: 313
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 5000 iterations x 4 chains 
#>  
#> 
#> Sampling from joint posterior, 10000 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 

# Add species-specific effects of site covariates in occupancy probabilities
res1 <- occumb(formula_psi = ~ cov2, data = data)        # Continuous covariate
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 26
#>    Total graph size: 376
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 5000 iterations x 4 chains 
#>  
#> 
#> Sampling from joint posterior, 10000 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 
res2 <- occumb(formula_psi = ~ cov3, data = data)        # Categorical covariate
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 26
#>    Total graph size: 376
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 5000 iterations x 4 chains 
#>  
#> 
#> Sampling from joint posterior, 10000 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 
res3 <- occumb(formula_psi = ~ cov2 * cov3, data = data) # Interaction
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 43
#>    Total graph size: 516
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 5000 iterations x 4 chains 
#>  
#> 
#> Sampling from joint posterior, 10000 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 
# Add species covariate in the three parameters
# Note that species covariates are modeled as common effects
res4 <- occumb(formula_phi_shared = ~ cov1, data = data)   # phi
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 20
#>    Total graph size: 321
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 5000 iterations x 4 chains 
#>  
#> 
#> Sampling from joint posterior, 10000 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 
res5 <- occumb(formula_theta_shared = ~ cov1, data = data) # theta
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 20
#>    Total graph size: 321
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 5000 iterations x 4 chains 
#>  
#> 
#> Sampling from joint posterior, 10000 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 
res6 <- occumb(formula_psi_shared = ~ cov1, data = data)   # psi
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 20
#>    Total graph size: 321
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 5000 iterations x 4 chains 
#>  
#> 
#> Sampling from joint posterior, 10000 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 
# Add replicate covariates
# Note that replicate covariates can only be specified for theta and phi
res7 <- occumb(formula_phi = ~ cov4, data = data)   # phi
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 26
#>    Total graph size: 420
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 5000 iterations x 4 chains 
#>  
#> 
#> Sampling from joint posterior, 10000 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 
res8 <- occumb(formula_theta = ~ cov4, data = data) # theta
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 26
#>    Total graph size: 394
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 5000 iterations x 4 chains 
#>  
#> 
#> Sampling from joint posterior, 10000 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 
# Specify MCMC settings explicitly
res9 <- occumb(data = data,
               n.chains = 1, n.burnin = 1000, n.thin = 1, n.iter = 2000)
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 12
#>    Unobserved stochastic nodes: 19
#>    Total graph size: 313
#> 
#> Initializing model
#> 
#> Adaptive phase..... 
#> Adaptive phase complete 
#>  
#> 
#>  Burn-in phase, 1000 iterations x 1 chains 
#>  
#> 
#> Sampling from joint posterior, 1000 iterations x 1 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 
res10 <- occumb(data = data, parallel = TRUE, n.cores = 2) # Run MCMC in parallel
#> 
#> Processing function input....... 
#> 
#> Done. 
#>  
#> Beginning parallel processing using 2 cores. Console output will be suppressed.
#> 
#> Parallel processing completed.
#> 
#> Calculating statistics....... 
#> 
#> Done. 
# }
```
