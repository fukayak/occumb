# Introduction to occumb

This section briefly describes the steps involved in the series of
model-based analyses of eDNA metabarcoding data using the `occumb` R
package.

## Prepare dataset

We will use the package’s built-in data `fish` (see
[`?fish`](https://fukayak.github.io/occumb/dev/reference/fish.md) for
documentation) to analyze the sequence count data using the `occumb`
package. The [`summary()`](https://rdrr.io/r/base/summary.html) function
can be used to provide an overview of the dataset.

``` r

data(fish)
summary(fish)
```

``` r

#> Sequence read counts:
#>  Number of species, I = 50
#>  Number of sites, J = 50
#>  Maximum number of replicates per site, K = 3
#>  Number of missing observations = 6
#>  Number of replicates per site: 2.88 (average), 0.33 (sd)
#>  Sequencing depth: 77910 (average), 98034.7 (sd)
#>
#> Species covariates:
#>  mismatch (continuous)
#> Site covariates:
#>  riverbank (categorical)
#> Replicate covariates:
#>  (None)
#>
#> Labels for species:
#>  Abbottina rivularis, Acanthogobius lactipes, Acheilognathus macropterus, Acheilognathus rhombeus, Anguilla japonica, Biwia zezera, Carassius cuvieri, Carassius spp., Channa argus, Ctenopharyngodon idella, Cyprinus carpio, Gambusia affinis, Gnathopogon spp., Gymnogobius castaneus, Gymnogobius petschiliensis, Gymnogobius urotaenia, Hemibarbus spp., Hypomesus nipponensis, Hypophthalmichthys spp., Hyporhamphus intermedius, Ictalurus punctatus, Ischikauia steenackeri, Lepomis macrochirus macrochirus, Leucopsarion petersii, Megalobrama amblycephala, Micropterus dolomieu dolomieu, Micropterus salmoides, Misgurnus spp., Monopterus albus, Mugil cephalus cephalus, Mylopharyngodon piceus, Nipponocypris sieboldii, Nipponocypris temminckii, Opsariichthys platypus, Opsariichthys uncirostris uncirostris, Oryzias latipes, Plecoglossus altivelis altivelis, Pseudogobio spp., Pseudorasbora parva, Rhinogobius spp., Rhodeus ocellatus ocellatus, Salangichthys microdon, Sarcocheilichthys variegatus microoculus, Silurus asotus, Squalidus chankaensis biwae, Tachysurus tokiensis, Tanakia lanceolata, Tribolodon brandtii maruta, Tribolodon hakonensis, Tridentiger spp.
#> Labels for sites:
#>  1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50
#> Labels for replicates:
#>  L, C, R
```

A summary of the sequence read count data can be found in the first
block of the output. Data were obtained from samples taken from 50 sites
\times (up to) three replicates, with 50 fish species recorded. A
summary of the missing samples, number of replicates per site, and
sequencing depth (i.e., the total number of sequence reads per sample)
is also presented. The second block of the output indicates that the
`fish` data also have two covariates: one continuous species covariate,
`mismatch`, and one discrete site covariate, `riverbank`, which can be
used in the following analysis. The third block of the output shows the
labels assigned to the 50 species, 50 sites, and three replicates.

As such, the `fish` data brought together a set of data relevant to the
analysis using the `occumb` package. When analyzing one’s own dataset,
you can use
[`occumbData()`](https://fukayak.github.io/occumb/dev/reference/occumbData.md)
to set up a data object.

If you want to display the entire data, just type `fish`.

``` r

fish # Result not shown
```

## Fit models

Using the `fish` dataset (or the dataset constructed with
[`occumbData()`](https://fukayak.github.io/occumb/dev/reference/occumbData.md)),
one can fit a community site occupancy model for eDNA metabarcoding
using the
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
function which fits the model in a fully Bayesian approach via the
Markov Chain Monte Carlo (MCMC) method implemented in
[JAGS](https://mcmc-jags.sourceforge.io/).

[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
has several arguments that accept model formulas to fit different model
variants using the usual R formula syntax. See
[`vignette("model_specification")`](https://fukayak.github.io/occumb/dev/articles/model_specification.md)
for an overview of the models that
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
can fit and details on how to specify models.

Fitting a null model (i.e., an intercept-only model, although the value
of the intercept is species-specific) is very simple, as follows:

``` r

fit0 <- occumb(data = fish, parallel = TRUE)
```

This model fitting can take approximately one hour. Given that
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
fits a class of complex hierarchical models with many parameters and
unknown variables, it may require, depending on the dataset size, a long
time and/or a lot of memory for model fitting. For faster model fitting,
users are encouraged to set `parallel = TRUE` to enable parallel
computations and `engine = "NIMBLE"` to use the NIMBLE MCMC engine (see
[`vignette("mcmc_engine_options")`](https://fukayak.github.io/occumb/dev/articles/mcmc_engine_options.md)).

A model incorporating species and site covariates from the `fish`
dataset can be fitted as follows:

``` r

set.seed(1)
fit1 <- occumb(
  formula_psi = ~riverbank,
  formula_phi_shared = ~mismatch,
  data = fish,
  parallel = TRUE,
  n.cores = 4
)
```

Here, the `riverbank` is specified as the covariate for site occupancy
probability (`psi`) in the `formula_psi` argument, and `mismatch` as the
covariate for the relative dominance of sequence (`phi`) in the
`formula_phi_shared` argument. In the latter, since `mismatch` is a
species covariate, the `formula_phi_shared` argument is used instead of
`formula_phi` so that the effect of `mismatch` is constant across
species; see
[`vignette("model_specification")`](https://fukayak.github.io/occumb/dev/articles/model_specification.md)
for more details.

Thus, as in the generalized linear models (GLMs), model parameters can
be expressed as functions of covariates, and
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
allows straightforward covariate specification using the formula syntax.
We will see later how to examine the estimated parameter values and
covariate effects.

[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
also has several arguments for controlling the MCMC computation to fit
the model. For example, to obtain more precise posterior estimates than
in the above example, one can explicitly set `n.iter` and `n.thin`
arguments to obtain longer and less autocorrelated MCMC samples. In the
following, `n.iter` and `n.thin` are set to twice the default.

``` r

fit1x <- occumb(
  formula_psi = ~riverbank,
  formula_phi_shared = ~mismatch,
  data = fish,
  n.thin = 20,
  n.iter = 40000,
  parallel = TRUE
)
```

Note that when fitting a model using
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md),
a warning message `"At least one Rhat value could not be calculated."`
may appear. Usually, this warning can be ignored safely. In models fit
by
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md),
the values of some latent variables may not change across MCMC
iterations, making it impossible to compute `Rhat` values for them. This
is the correct behavior of the model, but it can cause the above warning
to be displayed even when the MCMC method is working properly.

## Check posterior samples

With the `fit1` object, we will examine how to access and diagnose the
posterior sample obtained using
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md).

Enter the object name `fit1` to display a summary of the MCMC results,
including a table of posterior estimates for each saved parameter.

``` r

fit1 # Result not shown
```

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) function
draws a trace plot and density plot for each parameter. Here we select
the four community means (`Mu`).

``` r

plot(fit1, parameters = "Mu")
```

![](images/plot_fit1.png)

Users of the [jagsUI](https://kenkellner.com/jagsUI/) package should be
familiar with the outputs of these operations. Model fitting in
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
relies on functions provided by the
[jagsUI](https://kenkellner.com/jagsUI/) package, and the above
operations apply `print` and `plot` methods to
[jagsUI](https://kenkellner.com/jagsUI/) objects.

The [`summary()`](https://rdrr.io/r/base/summary.html) function provides
a high-level summary of the results. This is based on a previous version
of the `summary` method for [jagsUI](https://kenkellner.com/jagsUI/)
objects (implemented until [jagsUI](https://kenkellner.com/jagsUI/)
package version 1.5.2) and is modified for the
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
output, which displays a data summary, model equations, MCMC settings,
and a quick overview of the convergence of the relevant model
parameters.

``` r

summary(fit1)
```

``` r

#> Summary for an occumbFit object
#>
#> Summary of data:
#>  Number of species, I = 50
#>  Number of sites, J = 50
#>  Maximum number of replicates per site, K = 3
#>  Number of missing observations = 6
#>  Number of replicates per site: 2.88 (average), 0.33 (sd)
#>  Sequencing depth: 77910 (average), 98034.7 (sd)
#>
#> Model specification:
#>  formula_phi:          ~ 1
#>  formula_theta:        ~ 1
#>  formula_psi:          ~ riverbank
#>  formula_phi_shared:   ~ mismatch
#>  formula_theta_shared: ~ 1
#>  formula_psi_shared:   ~ 1
#>  Mu and shared effects: Normal(mean = 0, sd = 2)
#>  sigma: Half-normal(scale = 1)
#>  Correlation matrix: LKJ(1)
#>
#> Saved parameters:
#>  Mu sigma rho alpha beta gamma alpha_shared phi theta psi z pi
#>
#> MCMC ran in parallel for 47.907 minutes at time 2026-12-27 00:03:11.665722:
#>  For each of 4 chains:
#>   Adaptation:            100 iterations (sufficient)
#>   Burn-in:               10000 iterations
#>   Thin rate:             10 iterations
#>   Total chain length:    20100 iterations
#>   Posterior sample size: 1000 draws
#>
#> Summary of posterior samples:
#>  Mu:
#>   Number of parameters: 4
#>   Rhat:  1.001 (min), 1.003 (median), 1.005 (mean), 1.015 (max)
#>   n.eff: 270 (min), 2817 (median), 2476 (mean), 4000 (max)
#>  sigma:
#>   Number of parameters: 4
#>   Rhat:  1.001 (min), 1.006 (median), 1.03 (mean), 1.11 (max)
#>   n.eff: 32 (min), 1020 (median), 1518 (mean), 4000 (max)
#>  rho:
#>   Number of parameters: 6
#>   Rhat:  1.004 (min), 1.008 (median), 1.018 (mean), 1.054 (max)
#>   n.eff: 89 (min), 398 (median), 593.8 (mean), 2011 (max)
#>  alpha:
#>   Number of parameters: 50
#>   Rhat:  1 (min), 1.007 (median), 1.009 (mean), 1.024 (max)
#>   n.eff: 138 (min), 429 (median), 707.5 (mean), 3618 (max)
#>  beta:
#>   Number of parameters: 50
#>   Rhat:  1 (min), 1.002 (median), 1.002 (mean), 1.006 (max)
#>   n.eff: 479 (min), 1873 (median), 2143.8 (mean), 4000 (max)
#>  gamma:
#>   Number of parameters: 100
#>   Rhat:  1 (min), 1.006 (median), 1.008 (mean), 1.03 (max)
#>   n.eff: 88 (min), 650 (median), 1153.2 (mean), 4000 (max)
#>  alpha_shared:
#>   Number of parameters: 1
#>   Rhat:  1.024
#>   n.eff: 134
#>  phi:
#>   Number of parameters: 50
#>   Rhat:  1 (min), 1.001 (median), 1.003 (mean), 1.016 (max)
#>   n.eff: 200 (min), 2225 (median), 2315.6 (mean), 4000 (max)
#>  theta:
#>   Number of parameters: 50
#>   Rhat:  1 (min), 1.001 (median), 1.002 (mean), 1.006 (max)
#>   n.eff: 449 (min), 1869.5 (median), 2228.8 (mean), 4000 (max)
#>  psi:
#>   Number of parameters: 2500
#>   Rhat:  1 (min), 1.002 (median), 1.004 (mean), 1.022 (max)
#>   n.eff: 135 (min), 1445 (median), 1927.8 (mean), 4000 (max)
#>  z:
#>   Number of parameters: 2500
#>   Rhat:  1 (min), 1.004 (median), 1.007 (mean), 1.156 (max), 946 (Number of NAs)
#>   n.eff: 1 (min), 1498.5 (median), 1801.4 (mean), 4000 (max)
#>  pi:
#>   Number of parameters: 7500
#>   Rhat:  1 (min), 1.066 (median), 1.093 (mean), 1.293 (max), 26 (Number of NAs)
#>   n.eff: 1 (min), 1 (median), 1025.7 (mean), 4000 (max)
```

Convergence of the MCMC algorithm is determined based on the `Rhat`
value, which becomes 1 when the chains are converged. Customarily,
`Rhat` values of less than 1.1 will be required for the parameters of
interest. Overall, the `fit1` model is close to convergence, but the
convergence of `sigma`, which describes variation in species effects, is
not good (i.e., a maximum `Rhat` of 1.11); hence, longer MCMC runs will
be required for a formal inference. The remaining examples illustrate
how to work with the output.

The
[`get_post_samples()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
and
[`get_post_summary()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
functions can be used to access the posterior samples of individual
parameters or their summaries. This may require understanding the model
parameters and their names: see
[`vignette("model_specification")`](https://fukayak.github.io/occumb/dev/articles/model_specification.md)
for details. As an example, we attempt to obtain a posterior summary of
the site occupancy probability `psi` using the
[`get_post_summary()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
function.

``` r

post_summary_psi <- get_post_summary(fit1, "psi")
post_summary_psi[1:8, ]
```

``` r

#>               mean         sd       2.5%        25%        50%       75%
#> psi[1,1] 0.6554829 0.07973987 0.48626298 0.60452771 0.66121849 0.7128083
#> psi[2,1] 0.2953047 0.09109919 0.13861200 0.22938614 0.28808743 0.3519204
#> psi[3,1] 0.3853630 0.08527668 0.22874161 0.32487306 0.38322533 0.4431395
#> psi[4,1] 0.1698865 0.06883810 0.06025117 0.12026411 0.16125198 0.2090468
#> psi[5,1] 0.2055954 0.08986757 0.07509665 0.14120349 0.19166727 0.2523772
#> psi[6,1] 0.1077235 0.06203142 0.02452892 0.06351584 0.09549761 0.1384887
#> psi[7,1] 0.8384777 0.05587830 0.71889163 0.80319920 0.84189426 0.8787883
#> psi[8,1] 0.9374958 0.02889744 0.86772023 0.92222130 0.94170831 0.9585945
#>              97.5%     Rhat n.eff overlap0 f
#> psi[1,1] 0.7917795 1.006303   390        0 1
#> psi[2,1] 0.4938556 1.006207   426        0 1
#> psi[3,1] 0.5563835 1.001036  4000        0 1
#> psi[4,1] 0.3280637 1.001220  3533        0 1
#> psi[5,1] 0.4224879 1.001968  2158        0 1
#> psi[6,1] 0.2618813 1.004420  1766        0 1
#> psi[7,1] 0.9364212 1.011656   215        0 1
#> psi[8,1] 0.9808661 1.002147  1413        0 1
```

In the `fit1` model, `psi` was assumed to have different values for each
site depending on the `riverbank` covariate (remember the `formula_psi`
argument for `fit1`). Therefore, `psi` was estimated for each of the 50
species \times 50 sites (note that `psi` differs for each species by
default), and the two subscripts in brackets distinguish them. Which
species and site parameter was `psi[1,1]` about? How about `psi[2,1]`?
Information regarding the dimensions of the parameters is provided in
the attributes of the resulting object.

``` r

attributes(post_summary_psi)$dimension
```

``` r

#> [1] "Species" "Site"
```

``` r

attributes(post_summary_psi)$label
```

``` r

#> $Species
#>  [1] "Abbottina rivularis"
#>  [2] "Acanthogobius lactipes"
#>  [3] "Acheilognathus macropterus"
#>  [4] "Acheilognathus rhombeus"
#>  [5] "Anguilla japonica"
#>  [6] "Biwia zezera"
#>  [7] "Carassius cuvieri"
#>  [8] "Carassius spp."
#>  [9] "Channa argus"
#> [10] "Ctenopharyngodon idella"
#> [11] "Cyprinus carpio"
#> [12] "Gambusia affinis"
#> [13] "Gnathopogon spp."
#> [14] "Gymnogobius castaneus"
#> [15] "Gymnogobius petschiliensis"
#> [16] "Gymnogobius urotaenia"
#> [17] "Hemibarbus spp."
#> [18] "Hypomesus nipponensis"
#> [19] "Hypophthalmichthys spp."
#> [20] "Hyporhamphus intermedius"
#> [21] "Ictalurus punctatus"
#> [22] "Ischikauia steenackeri"
#> [23] "Lepomis macrochirus macrochirus"
#> [24] "Leucopsarion petersii"
#> [25] "Megalobrama amblycephala"
#> [26] "Micropterus dolomieu dolomieu"
#> [27] "Micropterus salmoides"
#> [28] "Misgurnus spp."
#> [29] "Monopterus albus"
#> [30] "Mugil cephalus cephalus"
#> [31] "Mylopharyngodon piceus"
#> [32] "Nipponocypris sieboldii"
#> [33] "Nipponocypris temminckii"
#> [34] "Opsariichthys platypus"
#> [35] "Opsariichthys uncirostris uncirostris"
#> [36] "Oryzias latipes"
#> [37] "Plecoglossus altivelis altivelis"
#> [38] "Pseudogobio spp."
#> [39] "Pseudorasbora parva"
#> [40] "Rhinogobius spp."
#> [41] "Rhodeus ocellatus ocellatus"
#> [42] "Salangichthys microdon"
#> [43] "Sarcocheilichthys variegatus microoculus"
#> [44] "Silurus asotus"
#> [45] "Squalidus chankaensis biwae"
#> [46] "Tachysurus tokiensis"
#> [47] "Tanakia lanceolata"
#> [48] "Tribolodon brandtii maruta"
#> [49] "Tribolodon hakonensis"
#> [50] "Tridentiger spp."
#>
#> $Site
#>  [1] "1"  "2"  "3"  "4"  "5"  "6"  "7"  "8"  "9"  "10" "11" "12" "13" "14" "15"
#> [16] "16" "17" "18" "19" "20" "21" "22" "23" "24" "25" "26" "27" "28" "29" "30"
#> [31] "31" "32" "33" "34" "35" "36" "37" "38" "39" "40" "41" "42" "43" "44" "45"
#> [46] "46" "47" "48" "49" "50"
```

Thus, from the `$dimension` attribute, one can know that the first
subscript of `psi` represents species and the second sites. From the
`$label` attribute, one can know that `psi[1,1]` represents the value of
`psi` for *Abbottina rivularis* at site 1, and `psi[2,1]` represents the
value of `psi` for *Acanthogobius lactipes* at site 1.

Let us also look at the posterior summary of `gamma`, which denotes
species-specific effects on `psi`.

``` r

post_summary_gamma <- get_post_summary(fit1, "gamma")
attributes(post_summary_gamma)$dimension
```

``` r

#> [1] "Species" "Effects"
```

``` r

attributes(post_summary_gamma)$label$Effects
```

``` r

#> [1] "(Intercept)"                 "riverbankwithout_vegetation"
```

For each species, `gamma` includes the intercept and the change in logit
of occupancy when vegetation is absent (`riverbankwithout_vegetation`).
Rows 51 to 58 show the latter effect for the first eight species.

``` r

post_summary_gamma[51:58, ]
```

``` r

#>                  mean        sd      2.5%        25%        50%        75%
#> gamma[1,2] -0.7637268 0.3888444 -1.390833 -1.0460449 -0.8199244 -0.5345715
#> gamma[2,2] -0.6736714 0.4458622 -1.397782 -0.9890292 -0.7299622 -0.4133903
#> gamma[3,2] -1.0783982 0.3770699 -1.870277 -1.2881633 -1.0734616 -0.8526692
#> gamma[4,2] -0.9643429 0.4502245 -1.879515 -1.2065974 -0.9768483 -0.7135055
#> gamma[5,2] -1.0084106 0.4946232 -2.060835 -1.2681459 -1.0015552 -0.7130753
#> gamma[6,2] -0.9552173 0.5074623 -2.042344 -1.2246300 -0.9642105 -0.6561510
#> gamma[7,2] -1.3669628 0.4213211 -2.361603 -1.6050358 -1.2984348 -1.0854277
#> gamma[8,2] -1.2541565 0.4336184 -2.230081 -1.4921317 -1.1913321 -0.9784105
#>                  97.5%     Rhat n.eff overlap0       f
#> gamma[1,2]  0.10818801 1.014836   182        1 0.95600
#> gamma[2,2]  0.33976312 1.019151   134        1 0.91500
#> gamma[3,2] -0.34702528 1.010229   671        0 0.99500
#> gamma[4,2] -0.02965744 1.005226  1380        0 0.97700
#> gamma[5,2] -0.03092106 1.008407   879        0 0.97800
#> gamma[6,2]  0.04221557 1.007126  2267        1 0.97100
#> gamma[7,2] -0.69802945 1.020370   127        0 0.99975
#> gamma[8,2] -0.49736345 1.007066   460        0 0.99750
```

The fourth community mean, `Mu[4]`, summarizes this effect across
species. Its negative posterior median suggests lower occupancy at sites
without vegetation.

``` r

get_post_summary(fit1, "Mu")
```

``` r

#>              mean        sd       2.5%        25%         50%        75%
#> Mu[1] -1.24127650 0.2423976 -1.7232621 -1.3987732 -1.23614355 -1.0815204
#> Mu[2]  1.16461138 0.2324315  0.7324647  1.0099994  1.15629880  1.3111700
#> Mu[3]  0.04309753 0.2998503 -0.5446508 -0.1507608  0.04126001  0.2388165
#> Mu[4] -1.02573046 0.1549586 -1.3326306 -1.1354903 -1.02362732 -0.9208603
#>            97.5%     Rhat n.eff overlap0       f
#> Mu[1] -0.7618934 1.014989   270        0 1.00000
#> Mu[2]  1.6309516 1.004085  1634        0 1.00000
#> Mu[3]  0.6492096 1.000564  4000        1 0.56225
#> Mu[4] -0.7297856 1.001062  4000        0 1.00000
#> attr(,"parameter")
#> [1] "Mu"
#> attr(,"dimension")
#> [1] "Effects"
#> attr(,"label")
#> attr(,"label")$Effects
#> [1] "phi | (Intercept)"                 "theta | (Intercept)"
#> [3] "psi | (Intercept)"                 "psi | riverbankwithout_vegetation"
```

Next, let us access the posterior samples rather than their summary
using the
[`get_post_samples()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
function. We extract the posterior sample of `psi` from `fit1` as an
example.

``` r

post_sample_psi <- get_post_samples(fit1, "psi")
dim(post_sample_psi)
```

``` r

#> [1] 4000   50   50
```

The resulting object, `post_sample_psi`, is a 3-dimensional array
containing the posterior sample of `psi`. Information on the dimensions
of the extracted sample is provided in the attributes.

``` r

attributes(post_sample_psi)
```

``` r

#> $dim
#> [1] 4000   50   50
#>
#> $parameter
#> [1] "psi"
#>
#> $dimension
#> [1] "Sample"  "Species" "Site"
#>
#> $label
#> $label$Sample
#> NULL
#>
#> $label$Species
#>  [1] "Abbottina rivularis"
#>  [2] "Acanthogobius lactipes"
#>  [3] "Acheilognathus macropterus"
#>  [4] "Acheilognathus rhombeus"
#>  [5] "Anguilla japonica"
#>  [6] "Biwia zezera"
#>  [7] "Carassius cuvieri"
#>  [8] "Carassius spp."
#>  [9] "Channa argus"
#> [10] "Ctenopharyngodon idella"
#> [11] "Cyprinus carpio"
#> [12] "Gambusia affinis"
#> [13] "Gnathopogon spp."
#> [14] "Gymnogobius castaneus"
#> [15] "Gymnogobius petschiliensis"
#> [16] "Gymnogobius urotaenia"
#> [17] "Hemibarbus spp."
#> [18] "Hypomesus nipponensis"
#> [19] "Hypophthalmichthys spp."
#> [20] "Hyporhamphus intermedius"
#> [21] "Ictalurus punctatus"
#> [22] "Ischikauia steenackeri"
#> [23] "Lepomis macrochirus macrochirus"
#> [24] "Leucopsarion petersii"
#> [25] "Megalobrama amblycephala"
#> [26] "Micropterus dolomieu dolomieu"
#> [27] "Micropterus salmoides"
#> [28] "Misgurnus spp."
#> [29] "Monopterus albus"
#> [30] "Mugil cephalus cephalus"
#> [31] "Mylopharyngodon piceus"
#> [32] "Nipponocypris sieboldii"
#> [33] "Nipponocypris temminckii"
#> [34] "Opsariichthys platypus"
#> [35] "Opsariichthys uncirostris uncirostris"
#> [36] "Oryzias latipes"
#> [37] "Plecoglossus altivelis altivelis"
#> [38] "Pseudogobio spp."
#> [39] "Pseudorasbora parva"
#> [40] "Rhinogobius spp."
#> [41] "Rhodeus ocellatus ocellatus"
#> [42] "Salangichthys microdon"
#> [43] "Sarcocheilichthys variegatus microoculus"
#> [44] "Silurus asotus"
#> [45] "Squalidus chankaensis biwae"
#> [46] "Tachysurus tokiensis"
#> [47] "Tanakia lanceolata"
#> [48] "Tribolodon brandtii maruta"
#> [49] "Tribolodon hakonensis"
#> [50] "Tridentiger spp."
#>
#> $label$Site
#>  [1] "1"  "2"  "3"  "4"  "5"  "6"  "7"  "8"  "9"  "10" "11" "12" "13" "14" "15"
#> [16] "16" "17" "18" "19" "20" "21" "22" "23" "24" "25" "26" "27" "28" "29" "30"
#> [31] "31" "32" "33" "34" "35" "36" "37" "38" "39" "40" "41" "42" "43" "44" "45"
#> [46] "46" "47" "48" "49" "50"
```

Thus, the second dimension of `post_sample_psi` corresponds to species
and the third to sites. The labels for species and sites indicate that
`post_sample_psi[, 1, 1]` contains the posterior sample of `psi` of
*Abbottina rivularis* at site 1.

``` r

post_sample_psi[1:28, 1, 1]
```

``` r

#>  [1] 0.6226716 0.6629197 0.5936060 0.7133668 0.5680323 0.7385005 0.6331859
#>  [8] 0.3928716 0.5966459 0.6809891 0.5145932 0.5550714 0.6177013 0.5041082
#> [15] 0.6300743 0.7616194 0.8128892 0.6632681 0.6369996 0.6867238 0.7380547
#> [22] 0.6973084 0.6817603 0.6704903 0.6687342 0.6645940 0.4607121 0.7495317
```

## Predict parameter values

In
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md),
three parameters, `psi`, `theta`, and `phi`, can be modeled as a
function of covariates (see
[`vignette("model_specification")`](https://fukayak.github.io/occumb/dev/articles/model_specification.md)
for details). Prediction of these parameters conditional on a given set
of covariate values can be easily obtained using the
[`predict()`](https://rdrr.io/r/stats/predict.html) function to the
fitted object.

The [`predict()`](https://rdrr.io/r/stats/predict.html) function has the
`newdata` argument that accepts an optional dataset object used for
prediction. If `newdata` is not specified, predictions are made using
the fitted covariates; this could be an alternative to the
[`get_post_summary()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
and
[`get_post_samples()`](https://fukayak.github.io/occumb/dev/reference/get_posterior.md)
functions for accessing posterior summaries and posterior samples of
parameters. For example, the following will output a 3-dimensional array
of the posterior median and upper and lower limits of the 95% credible
interval for `psi` of the 50 species and 50 sites.

``` r

predict_psi <- predict(fit1, parameter = "psi", type = "quantiles")
dim(predict_psi)
```

``` r

#> [1]  3 50 50
```

``` r

attributes(predict_psi)
```

``` r

#> $dim
#> [1]  3 50 50
#>
#> $dimnames
#> $dimnames[[1]]
#> [1] "50%"   "2.5%"  "97.5%"
#>
#> $dimnames[[2]]
#> NULL
#>
#> $dimnames[[3]]
#> NULL
#>
#>
#> $parameter
#> [1] "psi"
#>
#> $scale
#> [1] "response"
#>
#> $dimension
#> [1] "Statistics" "Species"    "Sites"
#>
#> $label
#> $label$Statistics
#> [1] "50%"   "2.5%"  "97.5%"
#>
#> $label$Species
#>  [1] "Abbottina rivularis"
#>  [2] "Acanthogobius lactipes"
#>  [3] "Acheilognathus macropterus"
#>  [4] "Acheilognathus rhombeus"
#>  [5] "Anguilla japonica"
#>  [6] "Biwia zezera"
#>  [7] "Carassius cuvieri"
#>  [8] "Carassius spp."
#>  [9] "Channa argus"
#> [10] "Ctenopharyngodon idella"
#> [11] "Cyprinus carpio"
#> [12] "Gambusia affinis"
#> [13] "Gnathopogon spp."
#> [14] "Gymnogobius castaneus"
#> [15] "Gymnogobius petschiliensis"
#> [16] "Gymnogobius urotaenia"
#> [17] "Hemibarbus spp."
#> [18] "Hypomesus nipponensis"
#> [19] "Hypophthalmichthys spp."
#> [20] "Hyporhamphus intermedius"
#> [21] "Ictalurus punctatus"
#> [22] "Ischikauia steenackeri"
#> [23] "Lepomis macrochirus macrochirus"
#> [24] "Leucopsarion petersii"
#> [25] "Megalobrama amblycephala"
#> [26] "Micropterus dolomieu dolomieu"
#> [27] "Micropterus salmoides"
#> [28] "Misgurnus spp."
#> [29] "Monopterus albus"
#> [30] "Mugil cephalus cephalus"
#> [31] "Mylopharyngodon piceus"
#> [32] "Nipponocypris sieboldii"
#> [33] "Nipponocypris temminckii"
#> [34] "Opsariichthys platypus"
#> [35] "Opsariichthys uncirostris uncirostris"
#> [36] "Oryzias latipes"
#> [37] "Plecoglossus altivelis altivelis"
#> [38] "Pseudogobio spp."
#> [39] "Pseudorasbora parva"
#> [40] "Rhinogobius spp."
#> [41] "Rhodeus ocellatus ocellatus"
#> [42] "Salangichthys microdon"
#> [43] "Sarcocheilichthys variegatus microoculus"
#> [44] "Silurus asotus"
#> [45] "Squalidus chankaensis biwae"
#> [46] "Tachysurus tokiensis"
#> [47] "Tanakia lanceolata"
#> [48] "Tribolodon brandtii maruta"
#> [49] "Tribolodon hakonensis"
#> [50] "Tridentiger spp."
#>
#> $label$Sites
#>  [1] "1"  "2"  "3"  "4"  "5"  "6"  "7"  "8"  "9"  "10" "11" "12" "13" "14" "15"
#> [16] "16" "17" "18" "19" "20" "21" "22" "23" "24" "25" "26" "27" "28" "29" "30"
#> [31] "31" "32" "33" "34" "35" "36" "37" "38" "39" "40" "41" "42" "43" "44" "45"
#> [46] "46" "47" "48" "49" "50"
```

One can obtain posterior samples of `psi` with the
[`predict()`](https://rdrr.io/r/stats/predict.html) function by
specifying `type = "samples"` instead of `type = "quantiles"`.

For an example of specifying the `newdata` argument, let us prepare a
new dataset containing two sites with different `riverbank` values.
Recall that in `fit1`, `psi` was expressed as a function of the site
covariate `riverbank`. Here, we use the new dataset created below to
predict `psi` of two sites with different `riverbank` values. In the
following, `fish_raw` is a data object built into the package that
stores the same data as `fish` in the list format (see
[`?fish_raw`](https://fukayak.github.io/occumb/dev/reference/fish_raw.md)
for documentation).

``` r

new_y <- array(1, dim = c(50, 2, 1))
new_riverbank <- factor(levels(fish_raw$riverbank))
dimnames(new_y)[[1]] <- dimnames(fish_raw$y)[[1]]
dimnames(new_y)[[2]] <- levels(fish_raw$riverbank)
newdata <- occumbData(
  y = new_y,
  spec_cov = list(mismatch = fish_raw$mismatch),
  site_cov = list(riverbank = new_riverbank)
)
```

Covariate values are relevant to the prediction but not the sequence
read counts. Hence, any hypothetical data may be given to the sequence
read count data, `y`, which was set to an array with elements of 1,
`new_y`, here. Let’s verify that `newdata` is a dataset with `I = 50`
species, `J = 2` sites, and `K = 1` replicate, including `mismatch` and
`riverbank` as covariates. Note that the first site is labeled (for
demonstration purposes) as a site with vegetation (`with_vegetation`)
and the second site as a site without vegetation (`without_vegetation`).

``` r

summary(newdata)
```

``` r

#> Sequence read counts:
#>  Number of species, I = 50
#>  Number of sites, J = 2
#>  Maximum number of replicates per site, K = 1
#>  Number of missing observations = 0
#>  Number of replicates per site: 1 (average), 0 (sd)
#>  Sequencing depth: 50 (average), 0 (sd)
#>
#> Species covariates:
#>  mismatch (continuous)
#> Site covariates:
#>  riverbank (categorical)
#> Replicate covariates:
#>  (None)
#>
#> Labels for species:
#>  Abbottina rivularis, Acanthogobius lactipes, Acheilognathus macropterus, Acheilognathus rhombeus, Anguilla japonica, Biwia zezera, Carassius cuvieri, Carassius spp., Channa argus, Ctenopharyngodon idella, Cyprinus carpio, Gambusia affinis, Gnathopogon spp., Gymnogobius castaneus, Gymnogobius petschiliensis, Gymnogobius urotaenia, Hemibarbus spp., Hypomesus nipponensis, Hypophthalmichthys spp., Hyporhamphus intermedius, Ictalurus punctatus, Ischikauia steenackeri, Lepomis macrochirus macrochirus, Leucopsarion petersii, Megalobrama amblycephala, Micropterus dolomieu dolomieu, Micropterus salmoides, Misgurnus spp., Monopterus albus, Mugil cephalus cephalus, Mylopharyngodon piceus, Nipponocypris sieboldii, Nipponocypris temminckii, Opsariichthys platypus, Opsariichthys uncirostris uncirostris, Oryzias latipes, Plecoglossus altivelis altivelis, Pseudogobio spp., Pseudorasbora parva, Rhinogobius spp., Rhodeus ocellatus ocellatus, Salangichthys microdon, Sarcocheilichthys variegatus microoculus, Silurus asotus, Squalidus chankaensis biwae, Tachysurus tokiensis, Tanakia lanceolata, Tribolodon brandtii maruta, Tribolodon hakonensis, Tridentiger spp.
#> Labels for sites:
#>  with_vegetation, without_vegetation
#> Labels for replicates:
#>  (None)
```

When the [`predict()`](https://rdrr.io/r/stats/predict.html) function is
applied with the `newdata` argument, predictions are made using the
covariate values contained in the `newdata`. The following will provide
a prediction of `psi` for each of the sites with and without vegetation.

``` r

predict(fit1, newdata = newdata, parameter = "psi", type = "quantiles")
```

``` r

#> , , 1
#>
#>            [,1]      [,2]      [,3]       [,4]       [,5]       [,6]      [,7]
#> 50%   0.6612185 0.2880874 0.3832253 0.16125197 0.19166727 0.09549761 0.8418943
#> 2.5%  0.4862630 0.1386120 0.2287416 0.06025116 0.07509665 0.02452888 0.7188916
#> 97.5% 0.7917795 0.4938556 0.5563835 0.32806368 0.42248791 0.26188131 0.9364212
#>            [,8]      [,9]     [,10]     [,11]     [,12]     [,13]      [,14]
#> 50%   0.9417083 0.6091720 0.4666634 0.9865880 0.1011809 0.8686991 0.16062276
#> 2.5%  0.8677202 0.4090788 0.2950926 0.9490107 0.0266131 0.7616246 0.06384231
#> 97.5% 0.9808662 0.8140673 0.6467187 0.9978416 0.2650429 0.9475314 0.32826531
#>            [,15]     [,16]     [,17]      [,18]     [,19]     [,20]     [,21]
#> 50%   0.12766290 0.9641324 0.8933560 0.20534713 0.5718848 0.2367069 0.8823842
#> 2.5%  0.04255249 0.9044988 0.7887544 0.06468154 0.3841471 0.1102012 0.7696628
#> 97.5% 0.28103856 0.9914188 0.9590001 0.47354372 0.7557605 0.4100399 0.9559307
#>           [,22]     [,23]      [,24]      [,25]      [,26]     [,27]     [,28]
#> 50%   0.7963991 0.7495550 0.07046441 0.15300137 0.11268374 0.8222710 0.9707367
#> 2.5%  0.6518980 0.5895000 0.01427021 0.05748608 0.03134505 0.6933052 0.9180470
#> 97.5% 0.9045321 0.8605729 0.21859639 0.33882075 0.28785038 0.9181904 0.9927946
#>            [,29]     [,30]      [,31]     [,32]     [,33]     [,34]     [,35]
#> 50%   0.07570164 0.5008887 0.08985802 0.4319672 0.2328860 0.8202558 0.5077180
#> 2.5%  0.01500680 0.3116816 0.02191098 0.2703528 0.1066503 0.6932817 0.3424619
#> 97.5% 0.24327860 0.6678843 0.24312187 0.6090285 0.4081303 0.9296397 0.7023438
#>           [,36]     [,37]     [,38]     [,39]     [,40]     [,41]      [,42]
#> 50%   0.6102565 0.1137626 0.5372408 0.9140555 0.9954016 0.8175185 0.14166485
#> 2.5%  0.4134534 0.0285183 0.3692016 0.8160886 0.9770869 0.6743016 0.03172724
#> 97.5% 0.8013306 0.3023853 0.7156091 0.9730054 0.9994940 0.9116647 0.42948187
#>            [,43]     [,44]     [,45]      [,46]      [,47]     [,48]     [,49]
#> 50%   0.15591852 0.5442977 0.3178516 0.14462653 0.17731568 0.3070693 0.1036391
#> 2.5%  0.05642247 0.3740323 0.1758212 0.04906785 0.06697992 0.1678587 0.0293595
#> 97.5% 0.34608338 0.7435913 0.4922622 0.33589539 0.35394761 0.4852970 0.2448501
#>           [,50]
#> 50%   0.9856887
#> 2.5%  0.9486131
#> 97.5% 0.9975332
#>
#> , , 2
#>
#>            [,1]      [,2]      [,3]       [,4]       [,5]       [,6]      [,7]
#> 50%   0.6612185 0.2880874 0.3832253 0.16125197 0.19166727 0.09549761 0.8418943
#> 2.5%  0.4862630 0.1386120 0.2287416 0.06025116 0.07509665 0.02452888 0.7188916
#> 97.5% 0.7917795 0.4938556 0.5563835 0.32806368 0.42248791 0.26188131 0.9364212
#>            [,8]      [,9]     [,10]     [,11]     [,12]     [,13]      [,14]
#> 50%   0.9417083 0.6091720 0.4666634 0.9865880 0.1011809 0.8686991 0.16062276
#> 2.5%  0.8677202 0.4090788 0.2950926 0.9490107 0.0266131 0.7616246 0.06384231
#> 97.5% 0.9808662 0.8140673 0.6467187 0.9978416 0.2650429 0.9475314 0.32826531
#>            [,15]     [,16]     [,17]      [,18]     [,19]     [,20]     [,21]
#> 50%   0.12766290 0.9641324 0.8933560 0.20534713 0.5718848 0.2367069 0.8823842
#> 2.5%  0.04255249 0.9044988 0.7887544 0.06468154 0.3841471 0.1102012 0.7696628
#> 97.5% 0.28103856 0.9914188 0.9590001 0.47354372 0.7557605 0.4100399 0.9559307
#>           [,22]     [,23]      [,24]      [,25]      [,26]     [,27]     [,28]
#> 50%   0.7963991 0.7495550 0.07046441 0.15300137 0.11268374 0.8222710 0.9707367
#> 2.5%  0.6518980 0.5895000 0.01427021 0.05748608 0.03134505 0.6933052 0.9180470
#> 97.5% 0.9045321 0.8605729 0.21859639 0.33882075 0.28785038 0.9181904 0.9927946
#>            [,29]     [,30]      [,31]     [,32]     [,33]     [,34]     [,35]
#> 50%   0.07570164 0.5008887 0.08985802 0.4319672 0.2328860 0.8202558 0.5077180
#> 2.5%  0.01500680 0.3116816 0.02191098 0.2703528 0.1066503 0.6932817 0.3424619
#> 97.5% 0.24327860 0.6678843 0.24312187 0.6090285 0.4081303 0.9296397 0.7023438
#>           [,36]     [,37]     [,38]     [,39]     [,40]     [,41]      [,42]
#> 50%   0.6102565 0.1137626 0.5372408 0.9140555 0.9954016 0.8175185 0.14166485
#> 2.5%  0.4134534 0.0285183 0.3692016 0.8160886 0.9770869 0.6743016 0.03172724
#> 97.5% 0.8013306 0.3023853 0.7156091 0.9730054 0.9994940 0.9116647 0.42948187
#>            [,43]     [,44]     [,45]      [,46]      [,47]     [,48]     [,49]
#> 50%   0.15591852 0.5442977 0.3178516 0.14462653 0.17731568 0.3070693 0.1036391
#> 2.5%  0.05642247 0.3740323 0.1758212 0.04906785 0.06697992 0.1678587 0.0293595
#> 97.5% 0.34608338 0.7435913 0.4922622 0.33589539 0.35394761 0.4852970 0.2448501
#>           [,50]
#> 50%   0.9856887
#> 2.5%  0.9486131
#> 97.5% 0.9975332
#>
#> attr(,"parameter")
#> [1] "psi"
#> attr(,"scale")
#> [1] "response"
#> attr(,"dimension")
#> [1] "Statistics" "Species"    "Sites"
#> attr(,"label")
#> attr(,"label")$Statistics
#> [1] "50%"   "2.5%"  "97.5%"
#>
#> attr(,"label")$Species
#>  [1] "Abbottina rivularis"
#>  [2] "Acanthogobius lactipes"
#>  [3] "Acheilognathus macropterus"
#>  [4] "Acheilognathus rhombeus"
#>  [5] "Anguilla japonica"
#>  [6] "Biwia zezera"
#>  [7] "Carassius cuvieri"
#>  [8] "Carassius spp."
#>  [9] "Channa argus"
#> [10] "Ctenopharyngodon idella"
#> [11] "Cyprinus carpio"
#> [12] "Gambusia affinis"
#> [13] "Gnathopogon spp."
#> [14] "Gymnogobius castaneus"
#> [15] "Gymnogobius petschiliensis"
#> [16] "Gymnogobius urotaenia"
#> [17] "Hemibarbus spp."
#> [18] "Hypomesus nipponensis"
#> [19] "Hypophthalmichthys spp."
#> [20] "Hyporhamphus intermedius"
#> [21] "Ictalurus punctatus"
#> [22] "Ischikauia steenackeri"
#> [23] "Lepomis macrochirus macrochirus"
#> [24] "Leucopsarion petersii"
#> [25] "Megalobrama amblycephala"
#> [26] "Micropterus dolomieu dolomieu"
#> [27] "Micropterus salmoides"
#> [28] "Misgurnus spp."
#> [29] "Monopterus albus"
#> [30] "Mugil cephalus cephalus"
#> [31] "Mylopharyngodon piceus"
#> [32] "Nipponocypris sieboldii"
#> [33] "Nipponocypris temminckii"
#> [34] "Opsariichthys platypus"
#> [35] "Opsariichthys uncirostris uncirostris"
#> [36] "Oryzias latipes"
#> [37] "Plecoglossus altivelis altivelis"
#> [38] "Pseudogobio spp."
#> [39] "Pseudorasbora parva"
#> [40] "Rhinogobius spp."
#> [41] "Rhodeus ocellatus ocellatus"
#> [42] "Salangichthys microdon"
#> [43] "Sarcocheilichthys variegatus microoculus"
#> [44] "Silurus asotus"
#> [45] "Squalidus chankaensis biwae"
#> [46] "Tachysurus tokiensis"
#> [47] "Tanakia lanceolata"
#> [48] "Tribolodon brandtii maruta"
#> [49] "Tribolodon hakonensis"
#> [50] "Tridentiger spp."
#>
#> attr(,"label")$Sites
#> [1] "with_vegetation"    "without_vegetation"
```

## Assess goodness-of-fit

Assessing the goodness-of-fit of a model is an essential step in data
analysis based on statistical models. The goodness-of-fit of the models
fitted with
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
is evaluated using the
[`gof()`](https://fukayak.github.io/occumb/dev/reference/gof.md)
function, which computes the Bayesian p-value using the posterior
predictive check approach. The Bayesian p-value may take extreme values
(e.g., `p < 0.05` or `p > 0.95`) when the model was poorly fitted.

``` r

set.seed(1, kind = "L'Ecuyer-CMRG")
gof_result <- gof(fit1, cores = 4)
```

For faster computation, it is recommended that the `cores` argument be
specified explicitly for parallel computations. By default, the
[`gof()`](https://fukayak.github.io/occumb/dev/reference/gof.md)
function outputs a scatter plot of fit statistics (in this case, the
default Freeman-Tukey statistics).

Enter the name of the resulting object to summarize the results.

``` r

gof_result
```

``` r

#> Posterior predictive check for an occumbFit object:
#>  Statistics: Freeman-Tukey
#>  p-value:    0.1685
#>  Discrepancy statistics for observed data:   549.84 (mean), 17.73 (sd)
#>  Discrepancy statistics for replicated data: 528.33 (mean), 16.41 (sd)
```

A moderate p-value indicated a lack of evidence of the model’s
inadequacy in fitting.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) function
can be used to (re)draw a scatter plot of the fit statistics for the
resulting object.

``` r

plot(gof_result)
```

![](images/gof_fit1.png)

## Analyze study design

The model fitted with
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
can be used to identify eDNA metabarcoding study designs that can
effectively detect the species present. How many sites, within-site
replicates, and sequencing depths are required for reliable species
detection? What is the best balance between the number of sites visited,
number of within-site replicates, and sequencing depth under a limited
budget? The community site occupancy model fit by
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
answers these questions by predicting the number of species expected to
be detected using specific study designs.

[`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md)
and
[`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
are functions available for these purposes. These two functions assume
species diversity assessments at different spatial scales (i.e., the
former is for local (L) and the latter for regional (R)). Specifically,
[`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md)
is appropriate if you are interested in assessing species diversity only
for the study sites included in the dataset, and
[`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
is appropriate if you are interested in assessing species diversity in a
broader area that includes the study sites in the dataset (i.e., the
population of sites or a “metacommunity”).

In the context of the `fish` dataset,
[`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md)
evaluates the expected number of species detected per site at 50 sites
in the dataset under different combinations of number of replicates and
sequencing depth. For example, the following will give the expected
number of species detected per site (referred to as `Utility` below)
when the number of replicates `K` and the sequencing depth `N` take the
values (1, 2, 3) and (1000, 10000, 100000), respectively.

``` r

set.seed(2)
utilL1 <- eval_util_L(expand.grid(K = 1:3, N = c(1E3, 1E4, 1E5)),
  fit1,
  cores = 4
)
utilL1
```

``` r

#>   K     N  Utility
#> 1 1 1e+03 12.84150
#> 2 2 1e+03 16.56607
#> 3 3 1e+03 18.10891
#> 4 1 1e+04 14.28888
#> 5 2 1e+04 17.68152
#> 6 3 1e+04 18.89140
#> 7 1 1e+05 15.09380
#> 8 2 1e+05 18.25012
#> 9 3 1e+05 19.26938
```

It can be seen that as `K` and `N` increase, the `Utility` value
increases. For faster computation, it is recommended that the `cores`
argument be explicitly specified for parallel computation.

If one knows the cost per sequence read for high-throughput sequencing,
cost per replicate for library preparation, and research budget values,
the
[`list_cond_L()`](https://fukayak.github.io/occumb/dev/reference/list_cond_L.md)
function can be used to obtain a set of feasible settings under these
cost and budget values. This can be applied to
[`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md)
to identify the optimal study design under the budget constraints.

``` r

set.seed(3)
settings <- list_cond_L(
  budget = 875 * 1E3,
  lambda1 = 0.01,
  lambda2 = 5000,
  fit1
)
utilL2 <- eval_util_L(settings, fit1, cores = 4)
utilL2
```

``` r

#>   budget lambda1 lambda2 K          N  Utility
#> 1 875000    0.01    5000 1 1250000.00 15.60824
#> 2 875000    0.01    5000 2  375000.00 18.45273
#> 3 875000    0.01    5000 3   83333.33 19.24578
```

Hence, under this specific budget and cost, it is best to have `K = 3`
replicates per site for effective species detection.

In contrast to
[`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md),
[`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
considers differences in the number of sites visited. Nevertheless,
[`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md)
can be applied similarly as
[`eval_util_L()`](https://fukayak.github.io/occumb/dev/reference/eval_util_L.md).
In
[`eval_util_R()`](https://fukayak.github.io/occumb/dev/reference/eval_util_R.md),
`Utility` is the number of species expected to be detected in the region
of interest under the settings of number of sites `J`, number of
replicates `K`, and sequencing depth `N`. Because
[`list_cond_R()`](https://fukayak.github.io/occumb/dev/reference/list_cond_R.md)
may return a large list of possible settings, one may want to obtain a
manually restricted list using its `J` and/or `K` arguments.

``` r

set.seed(4)
utilR1 <- eval_util_R(expand.grid(J = 1:3, K = 1:3, N = c(1E3, 1E4, 1E5)),
  fit1,
  cores = 4
)
utilR1
```

``` r

#>    J K     N  Utility
#> 1  1 1 1e+03 12.89379
#> 2  2 1 1e+03 18.54637
#> 3  3 1 1e+03 22.08335
#> 4  1 2 1e+03 16.59644
#> 5  2 2 1e+03 22.77353
#> 6  3 2 1e+03 26.29747
#> 7  1 3 1e+03 18.07670
#> 8  2 3 1e+03 24.41441
#> 9  3 3 1e+03 28.06203
#> 10 1 1 1e+04 14.20910
#> 11 2 1 1e+04 20.19998
#> 12 3 1 1e+04 23.79425
#> 13 1 2 1e+04 17.58033
#> 14 2 2 1e+04 24.04004
#> 15 3 2 1e+04 27.53061
#> 16 1 3 1e+04 18.83281
#> 17 2 3 1e+04 25.41130
#> 18 3 3 1e+04 29.11811
#> 19 1 1 1e+05 15.09024
#> 20 2 1 1e+05 21.24554
#> 21 3 1 1e+05 24.90105
#> 22 1 2 1e+05 18.19806
#> 23 2 2 1e+05 24.78109
#> 24 3 2 1e+05 28.25642
#> 25 1 3 1e+05 19.31547
#> 26 2 3 1e+05 25.90721
#> 27 3 3 1e+05 29.67008
```

``` r

set.seed(5)
settings <- list_cond_R(
  budget = 1125 * 1E3,
  lambda1 = 0.01,
  lambda2 = 5000,
  lambda3 = 5000,
  J = seq(5, 50, 5),
  K = 1:4
)
utilR2 <- eval_util_R(settings, fit1, cores = 4)
utilR2
```

``` r

#>     budget lambda1 lambda2 lambda3  J K           N  Utility
#> 1  1125000    0.01    5000    5000  5 1 21500000.00 30.50912
#> 2  1125000    0.01    5000    5000 10 1 10250000.00 36.02956
#> 3  1125000    0.01    5000    5000 15 1  6500000.00 38.85456
#> 4  1125000    0.01    5000    5000 20 1  4625000.00 40.87212
#> 5  1125000    0.01    5000    5000 25 1  3500000.00 42.23010
#> 6  1125000    0.01    5000    5000 30 1  2750000.00 43.33247
#> 7  1125000    0.01    5000    5000 35 1  2214285.71 44.06768
#> 8  1125000    0.01    5000    5000 40 1  1812500.00 44.80947
#> 9  1125000    0.01    5000    5000 45 1  1500000.00 45.33836
#> 10 1125000    0.01    5000    5000 50 1  1250000.00 45.80591
#> 11 1125000    0.01    5000    5000  5 2 10500000.00 33.58680
#> 12 1125000    0.01    5000    5000 10 2  4875000.00 39.10450
#> 13 1125000    0.01    5000    5000 15 2  3000000.00 41.90192
#> 14 1125000    0.01    5000    5000 20 2  2062500.00 43.69641
#> 15 1125000    0.01    5000    5000 25 2  1500000.00 44.85771
#> 16 1125000    0.01    5000    5000 30 2  1125000.00 45.72114
#> 17 1125000    0.01    5000    5000 35 2   857142.86 46.38042
#> 18 1125000    0.01    5000    5000 40 2   656250.00 46.92282
#> 19 1125000    0.01    5000    5000 45 2   500000.00 47.26228
#> 20 1125000    0.01    5000    5000 50 2   375000.00 47.59235
#> 21 1125000    0.01    5000    5000  5 3  6833333.33 34.84456
#> 22 1125000    0.01    5000    5000 10 3  3083333.33 40.28349
#> 23 1125000    0.01    5000    5000 15 3  1833333.33 43.11958
#> 24 1125000    0.01    5000    5000 20 3  1208333.33 44.69621
#> 25 1125000    0.01    5000    5000 25 3   833333.33 45.87913
#> 26 1125000    0.01    5000    5000 30 3   583333.33 46.62781
#> 27 1125000    0.01    5000    5000 35 3   404761.90 47.24239
#> 28 1125000    0.01    5000    5000 40 3   270833.33 47.60994
#> 29 1125000    0.01    5000    5000 45 3   166666.67 47.93224
#> 30 1125000    0.01    5000    5000 50 3    83333.33 48.14024
#> 31 1125000    0.01    5000    5000  5 4  5000000.00 35.44906
#> 32 1125000    0.01    5000    5000 10 4  2187500.00 41.07136
#> 33 1125000    0.01    5000    5000 15 4  1250000.00 43.69589
#> 34 1125000    0.01    5000    5000 20 4   781250.00 45.38247
#> 35 1125000    0.01    5000    5000 25 4   500000.00 46.37076
#> 36 1125000    0.01    5000    5000 30 4   312500.00 47.10022
#> 37 1125000    0.01    5000    5000 35 4   178571.43 47.62948
#> 38 1125000    0.01    5000    5000 40 4    78125.00 47.94667
```
