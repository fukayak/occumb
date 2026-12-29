# Extract posterior samples or summary of parameters from a model-fit object.

`get_post_samples()` extracts posterior samples of the specified
parameters from a model-fit object.

`get_post_summary()` extracts posterior summary of the specified
parameters from a model-fit object.

## Usage

``` r
get_post_samples(
  fit,
  parameter = c("z", "pi", "phi", "theta", "psi", "alpha", "beta", "gamma",
    "alpha_shared", "beta_shared", "gamma_shared", "Mu", "sigma", "rho"),
  output_dataframe = FALSE
)

get_post_summary(
  fit,
  parameter = c("z", "pi", "phi", "theta", "psi", "alpha", "beta", "gamma",
    "alpha_shared", "beta_shared", "gamma_shared", "Mu", "sigma", "rho"),
  output_dataframe = FALSE
)
```

## Arguments

- fit:

  An `occumbFit` object.

- parameter:

  A string of parameter name. See Details for possible choices and
  corresponding parameters.

- output_dataframe:

  If `TRUE`, results are returned in data frame format.

## Value

By default, `get_post_samples()` returns a matrix or array with
posterior draws along the first dimension.

By default, `get_post_summary()` returns a matrix with one row per
element of the selected parameter. If the summary has only one row, the
function returns a named vector. As in
[`jags()`](https://kenkellner.com/jagsUI/reference/jags.html), the
summary includes the posterior mean, standard deviation, percentiles,
the `Rhat` statistic, and the effective sample size (`n.eff`). It also
includes `overlap0`, which indicates whether the 95% credible interval
contains zero, and `f`, the proportion of posterior draws with the same
sign as the mean.

When `output_dataframe = FALSE`, the `dimension` attribute identifies
the parameter dimensions and, for samples, the draw dimension. The
`label` attribute provides effect names and any relevant species, site,
or replicate names from the `dimnames` of the sequence read count array
`y`. For `z`, `pi`, `phi`, `theta`, and `psi`, `label` is omitted if
none of the relevant dimensions have names.

When `output_dataframe = TRUE`, the results are returned in data frame
format where the attributes obtained when `output_dataframe = FALSE` are
incorporated into the table.

## Details

The functions return posterior samples or a summary of one of the
following parameters in the model, stored in the model-fit object `fit`:

- `z`:

  Site occupancy status of species.

- `pi`:

  Multinomial probabilities of species sequence read counts. If a
  replicate has zero total reads and no species is captured in a given
  draw, `pi` is a vector of zeros marking undefined cell probabilities.

- `phi`:

  Sequence relative dominance of species.

- `theta`:

  Sequence capture probabilities of species.

- `psi`:

  Site occupancy probabilities of species.

- `alpha`:

  Species-specific effects on sequence relative dominance (`phi`).

- `beta`:

  Species-specific effects on sequence capture probabilities (`theta`).

- `gamma`:

  Species-specific effects on site occupancy probabilities (`psi`).

- `alpha_shared`:

  Effects on sequence relative dominance (`phi`) common across species.

- `beta_shared`:

  Effects on sequence capture probabilities (`theta`) that are common
  across species.

- `gamma_shared`:

  Effects on site occupancy probabilities (`psi`) that are common across
  species.

- `Mu`:

  Community-level averages of species-specific effects (`alpha`, `beta`,
  `gamma`).

- `sigma`:

  Standard deviations of species-specific effects (`alpha`, `beta`,
  `gamma`).

- `rho`:

  Correlation coefficients of the species-specific effects (`alpha`,
  `beta`, `gamma`).

See [the package
vignette](https://fukayak.github.io/occumb/articles/model_specification.html)
for details of these parameters.

Starting with version 2.0.0,
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
stores the contrasts used for model fitting. To obtain the correct
effect labels for models fitted with earlier versions, restore the
`options(contrasts = ...)` setting used when fitting the model before
extracting samples or summaries.

## Examples

``` r
# \donttest{
# Generate the smallest random dataset (2 species * 2 sites * 2 reps)
I <- 2 # Number of species
J <- 2 # Number of sites
K <- 2 # Number of replicates
y_named <- array(sample.int(I * J * K), dim = c(I, J, K))
dimnames(y_named) <- list(c("species 1", "species 2"),
                          c("site 1", "site 2"), NULL)
data_named <- occumbData(y = y_named)

# Keep only 10 draws per chain for this example
fit <- occumb(data = data_named, n.burnin = 5000, n.iter = 5100)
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
#>    Total graph size: 311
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
#> Sampling from joint posterior, 100 iterations x 4 chains 
#>  
#> 
#> Calculating statistics....... 
#> 
#> Done. 

# Extract posterior samples
(post_sample_z <- get_post_samples(fit, "z"))
#> , , 1
#> 
#>       [,1] [,2]
#>  [1,]    1    1
#>  [2,]    1    1
#>  [3,]    1    1
#>  [4,]    1    1
#>  [5,]    1    1
#>  [6,]    1    1
#>  [7,]    1    1
#>  [8,]    1    1
#>  [9,]    1    1
#> [10,]    1    1
#> [11,]    1    1
#> [12,]    1    1
#> [13,]    1    1
#> [14,]    1    1
#> [15,]    1    1
#> [16,]    1    1
#> [17,]    1    1
#> [18,]    1    1
#> [19,]    1    1
#> [20,]    1    1
#> [21,]    1    1
#> [22,]    1    1
#> [23,]    1    1
#> [24,]    1    1
#> [25,]    1    1
#> [26,]    1    1
#> [27,]    1    1
#> [28,]    1    1
#> [29,]    1    1
#> [30,]    1    1
#> [31,]    1    1
#> [32,]    1    1
#> [33,]    1    1
#> [34,]    1    1
#> [35,]    1    1
#> [36,]    1    1
#> [37,]    1    1
#> [38,]    1    1
#> [39,]    1    1
#> [40,]    1    1
#> 
#> , , 2
#> 
#>       [,1] [,2]
#>  [1,]    1    1
#>  [2,]    1    1
#>  [3,]    1    1
#>  [4,]    1    1
#>  [5,]    1    1
#>  [6,]    1    1
#>  [7,]    1    1
#>  [8,]    1    1
#>  [9,]    1    1
#> [10,]    1    1
#> [11,]    1    1
#> [12,]    1    1
#> [13,]    1    1
#> [14,]    1    1
#> [15,]    1    1
#> [16,]    1    1
#> [17,]    1    1
#> [18,]    1    1
#> [19,]    1    1
#> [20,]    1    1
#> [21,]    1    1
#> [22,]    1    1
#> [23,]    1    1
#> [24,]    1    1
#> [25,]    1    1
#> [26,]    1    1
#> [27,]    1    1
#> [28,]    1    1
#> [29,]    1    1
#> [30,]    1    1
#> [31,]    1    1
#> [32,]    1    1
#> [33,]    1    1
#> [34,]    1    1
#> [35,]    1    1
#> [36,]    1    1
#> [37,]    1    1
#> [38,]    1    1
#> [39,]    1    1
#> [40,]    1    1
#> 
#> attr(,"parameter")
#> [1] "z"
#> attr(,"dimension")
#> [1] "Sample"  "Species" "Site"   
#> attr(,"label")
#> attr(,"label")$Sample
#> NULL
#> 
#> attr(,"label")$Species
#> [1] "species 1" "species 2"
#> 
#> attr(,"label")$Site
#> [1] "site 1" "site 2"
#> 
# Look dimensions of the parameter
attributes(post_sample_z)
#> $dim
#> [1] 40  2  2
#> 
#> $parameter
#> [1] "z"
#> 
#> $dimension
#> [1] "Sample"  "Species" "Site"   
#> 
#> $label
#> $label$Sample
#> NULL
#> 
#> $label$Species
#> [1] "species 1" "species 2"
#> 
#> $label$Site
#> [1] "site 1" "site 2"
#> 
#> 

# Extract posterior summary
(post_summary_z <- get_post_summary(fit, "z"))
#>        mean sd 2.5% 25% 50% 75% 97.5% Rhat n.eff overlap0 f
#> z[1,1]    1  0    1   1   1   1     1   NA     1        0 1
#> z[2,1]    1  0    1   1   1   1     1   NA     1        0 1
#> z[1,2]    1  0    1   1   1   1     1   NA     1        0 1
#> z[2,2]    1  0    1   1   1   1     1   NA     1        0 1
#> attr(,"parameter")
#> [1] "z"
#> attr(,"dimension")
#> [1] "Species" "Site"   
#> attr(,"label")
#> attr(,"label")$Species
#> [1] "species 1" "species 2"
#> 
#> attr(,"label")$Site
#> [1] "site 1" "site 2"
#> 
# Look dimensions of the parameter
attributes(post_summary_z)
#> $dim
#> [1]  4 11
#> 
#> $dimnames
#> $dimnames[[1]]
#> [1] "z[1,1]" "z[2,1]" "z[1,2]" "z[2,2]"
#> 
#> $dimnames[[2]]
#>  [1] "mean"     "sd"       "2.5%"     "25%"      "50%"      "75%"     
#>  [7] "97.5%"    "Rhat"     "n.eff"    "overlap0" "f"       
#> 
#> 
#> $parameter
#> [1] "z"
#> 
#> $dimension
#> [1] "Species" "Site"   
#> 
#> $label
#> $label$Species
#> [1] "species 1" "species 2"
#> 
#> $label$Site
#> [1] "site 1" "site 2"
#> 
#> 
# }
```
