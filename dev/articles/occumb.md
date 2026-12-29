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

This model fitting can take approximately half an hour. Given that
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
fits a class of complex hierarchical models with many parameters and
unknown variables, it may require, depending on the dataset size, a long
time and/or a lot of memory for model fitting. To run MCMC chains in
parallel using separate R processes, set `parallel = TRUE`. For a
comparison of JAGS and NIMBLE and guidance on choosing an MCMC engine,
see
[`vignette("mcmc_engine_options")`](https://fukayak.github.io/occumb/dev/articles/mcmc_engine_options.md).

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
following, `n.iter` and `n.thin` are set so that the same number of
samples are obtained at a thinning rate twice the default value.

``` r

fit1x <- occumb(
  formula_psi = ~riverbank,
  formula_phi_shared = ~mismatch,
  data = fish,
  n.thin = 20,
  n.iter = 25000,
  parallel = TRUE
)
```

## Check posterior samples

With the `fit1` object, we will examine how to access and diagnose the
posterior sample obtained using
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md).

Enter the object name `fit1` to display a summary of the MCMC results,
including a table of posterior estimates for each saved parameter.

``` r

fit1 # Result not shown
```

When you print a fitted model, you may see the warning “Some Rhat values
could not be calculated.” This can happen when a latent variable remains
constant across MCMC iterations. For example, if species `i` was
detected at site `j`, then `z[i, j]` equals 1 in every draw. In such
cases, an undefined `Rhat` does not by itself indicate a convergence
problem. If some `Rhat` values exceed 1.1, you may also see a separate
warning, “Rhat values indicate convergence failure.”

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
#> MCMC ran in parallel for 26.109 minutes at time 2026-12-29 18:57:47.829254:
#>  For each of 4 chains:
#>   Adaptation:            100 iterations (sufficient)
#>   Burn-in:               5000 iterations
#>   Thin rate:             10 iterations
#>   Total chain length:    15100 iterations
#>   Posterior sample size: 1000 draws
#>
#> Summary of posterior samples:
#>  Mu:
#>   Number of parameters: 4
#>   Rhat:  1.002 (min), 1.004 (median), 1.01 (mean), 1.03 (max)
#>   n.eff: 96 (min), 1039 (median), 1167.5 (mean), 2496 (max)
#>  sigma:
#>   Number of parameters: 4
#>   Rhat:  1 (min), 1.006 (median), 1.019 (mean), 1.065 (max)
#>   n.eff: 55 (min), 635.5 (median), 1331.5 (mean), 4000 (max)
#>  rho:
#>   Number of parameters: 6
#>   Rhat:  1.004 (min), 1.011 (median), 1.017 (mean), 1.039 (max)
#>   n.eff: 100 (min), 331 (median), 342.5 (mean), 626 (max)
#>  alpha:
#>   Number of parameters: 50
#>   Rhat:  1.003 (min), 1.013 (median), 1.014 (mean), 1.036 (max)
#>   n.eff: 76 (min), 204.5 (median), 248.9 (mean), 884 (max)
#>  beta:
#>   Number of parameters: 50
#>   Rhat:  1 (min), 1.002 (median), 1.002 (mean), 1.009 (max)
#>   n.eff: 345 (min), 1312 (median), 1717.7 (mean), 4000 (max)
#>  gamma:
#>   Number of parameters: 100
#>   Rhat:  1 (min), 1.004 (median), 1.006 (mean), 1.021 (max)
#>   n.eff: 136 (min), 800 (median), 1313.4 (mean), 4000 (max)
#>  alpha_shared:
#>   Number of parameters: 1
#>   Rhat:  1.028
#>   n.eff: 100
#>  phi:
#>   Number of parameters: 50
#>   Rhat:  1 (min), 1.002 (median), 1.003 (mean), 1.026 (max)
#>   n.eff: 255 (min), 1489.5 (median), 1870.2 (mean), 4000 (max)
#>  theta:
#>   Number of parameters: 50
#>   Rhat:  1 (min), 1.002 (median), 1.002 (mean), 1.007 (max)
#>   n.eff: 384 (min), 1457.5 (median), 1805 (mean), 4000 (max)
#>  psi:
#>   Number of parameters: 2500
#>   Rhat:  1 (min), 1.002 (median), 1.003 (mean), 1.035 (max)
#>   n.eff: 108 (min), 1544 (median), 1942.5 (mean), 4000 (max)
#>  z:
#>   Number of parameters: 2500
#>   Rhat:  1 (min), 1.004 (median), 1.007 (mean), 1.134 (max), 946 (Number of NAs)
#>   n.eff: 1 (min), 1584.5 (median), 1809 (mean), 4000 (max)
#>  pi:
#>   Number of parameters: 7500
#>   Rhat:  1 (min), 1.067 (median), 1.092 (mean), 1.293 (max), 24 (Number of NAs)
#>   n.eff: 1 (min), 1 (median), 1015.6 (mean), 4000 (max)
```

Convergence of the MCMC algorithm is determined based on the `Rhat`
value, which becomes 1 when the chains are converged. Customarily,
`Rhat` values of less than 1.1 will be required for the parameters of
interest. In this run, except for some `z` and `pi`, the `Rhat` values
did not exceed 1.1.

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
#> psi[1,1] 0.6503976 0.08044291 0.48064850 0.59788799 0.65571706 0.7081573
#> psi[2,1] 0.2952732 0.09137359 0.13886765 0.23013194 0.28921457 0.3515572
#> psi[3,1] 0.3876590 0.08538098 0.22758266 0.32810457 0.38504076 0.4455523
#> psi[4,1] 0.1713998 0.07157084 0.05933789 0.12078369 0.16128003 0.2131460
#> psi[5,1] 0.2070498 0.09125422 0.07761139 0.14100321 0.19327846 0.2535344
#> psi[6,1] 0.1077713 0.06233376 0.02360550 0.06317874 0.09479012 0.1399923
#> psi[7,1] 0.8384633 0.05684177 0.71011789 0.80342124 0.84221060 0.8791182
#> psi[8,1] 0.9379535 0.02895227 0.86859759 0.92243200 0.94214294 0.9589680
#>              97.5%     Rhat n.eff overlap0 f
#> psi[1,1] 0.7916729 1.002788   866        0 1
#> psi[2,1] 0.4962038 1.003806  1224        0 1
#> psi[3,1] 0.5564778 1.000641  2274        0 1
#> psi[4,1] 0.3333897 1.003306   935        0 1
#> psi[5,1] 0.4292900 1.005510   677        0 1
#> psi[6,1] 0.2605287 1.000553  4000        0 1
#> psi[7,1] 0.9375588 1.004804   499        0 1
#> psi[8,1] 0.9806646 1.001644  1952        0 1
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
#> gamma[1,2] -0.7392622 0.3870714 -1.385756 -1.0266305 -0.7878763 -0.4933901
#> gamma[2,2] -0.6600481 0.4420817 -1.402792 -0.9728143 -0.7155605 -0.3998807
#> gamma[3,2] -1.0742861 0.3977208 -1.899838 -1.3048367 -1.0645506 -0.8325953
#> gamma[4,2] -0.9673146 0.4580277 -1.942451 -1.2145138 -0.9703621 -0.7017459
#> gamma[5,2] -0.9992076 0.4920646 -2.015134 -1.2678694 -1.0020812 -0.6917186
#> gamma[6,2] -0.9597026 0.5109418 -2.046480 -1.2355741 -0.9706509 -0.6563593
#> gamma[7,2] -1.3842832 0.4326248 -2.381329 -1.6405354 -1.3213415 -1.0956631
#> gamma[8,2] -1.2580066 0.4419294 -2.208706 -1.5112195 -1.2008060 -0.9806668
#>                  97.5%     Rhat n.eff overlap0       f
#> gamma[1,2]  0.10322472 1.008216   310        1 0.95600
#> gamma[2,2]  0.33609638 1.009556   279        1 0.91550
#> gamma[3,2] -0.27136926 1.003445  4000        0 0.99450
#> gamma[4,2] -0.01629170 1.002526  1181        0 0.97575
#> gamma[5,2] -0.02482617 1.003451  2312        0 0.97675
#> gamma[6,2]  0.06636066 1.004460   859        1 0.96975
#> gamma[7,2] -0.68900609 1.011309   225        0 0.99950
#> gamma[8,2] -0.46393187 1.009723   471        0 0.99775
```

The fourth community mean, `Mu[4]`, summarizes this effect across
species. Its posterior median was -1.03 on the logit scale (95% credible
interval from -1.33 to -0.73), suggesting lower occupancy at sites
without vegetation.

``` r

get_post_summary(fit1, "Mu")
```

``` r

#>             mean        sd       2.5%        25%         50%        75%
#> Mu[1] -1.2410503 0.2455868 -1.7319084 -1.3991453 -1.23966424 -1.0821522
#> Mu[2]  1.1729603 0.2237906  0.7459478  1.0200266  1.16832172  1.3211065
#> Mu[3]  0.0536575 0.3025469 -0.5253071 -0.1485088  0.05426779  0.2555168
#> Mu[4] -1.0244109 0.1521799 -1.3310399 -1.1304107 -1.02628233 -0.9209511
#>            97.5%     Rhat n.eff overlap0      f
#> Mu[1] -0.7530638 1.029746    96        0 1.0000
#> Mu[2]  1.6283611 1.004376   599        0 1.0000
#> Mu[3]  0.6554720 1.001686  1479        1 0.5745
#> Mu[4] -0.7325778 1.002628  2496        0 1.0000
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

#>  [1] 0.7354247 0.5139406 0.5543371 0.7036709 0.5007349 0.6917616 0.4395905
#>  [8] 0.7808891 0.4665268 0.6072209 0.7103928 0.5682740 0.4886569 0.6814628
#> [15] 0.5313324 0.7225271 0.4992449 0.5735069 0.5738628 0.5691439 0.5489890
#> [22] 0.3938507 0.5747490 0.6736655 0.7149319 0.6906743 0.6006812 0.6076482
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

[`predict()`](https://rdrr.io/r/stats/predict.html) uses the covariates
in `newdata` and ignores the sequence read counts. The placeholder array
`y` must still meet the requirements of
[`occumbData()`](https://fukayak.github.io/occumb/dev/reference/occumbData.md),
including at least one positive count in the entire array. Here we use
an array of ones.

Let’s verify that `newdata` is a dataset with `I = 50` species, `J = 2`
sites, and `K = 1` replicate, including `mismatch` and `riverbank` as
covariates. Note that the first site is labeled (for demonstration
purposes) as a site with vegetation (`with_vegetation`) and the second
site as a site without vegetation (`without_vegetation`).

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
#> 50%   0.6557171 0.2892146 0.3850408 0.16128003 0.19327846 0.09479005 0.8422106
#> 2.5%  0.4806485 0.1388677 0.2275827 0.05933786 0.07761139 0.02360547 0.7101179
#> 97.5% 0.7916729 0.4962038 0.5564778 0.33338972 0.42928998 0.26052873 0.9375588
#>            [,8]      [,9]     [,10]     [,11]      [,12]     [,13]      [,14]
#> 50%   0.9421429 0.6106741 0.4665862 0.9867968 0.09919319 0.8703883 0.16160509
#> 2.5%  0.8685976 0.4069157 0.2968484 0.9483771 0.02629111 0.7619594 0.06242207
#> 97.5% 0.9806646 0.8146328 0.6457483 0.9979039 0.26069033 0.9495283 0.32736447
#>            [,15]     [,16]     [,17]      [,18]     [,19]     [,20]     [,21]
#> 50%   0.12715615 0.9650160 0.8939934 0.20153366 0.5689572 0.2339874 0.8806461
#> 2.5%  0.04019586 0.9029948 0.7928266 0.06475654 0.3841104 0.1073324 0.7621074
#> 97.5% 0.28720926 0.9914752 0.9601821 0.46658020 0.7652830 0.4088111 0.9545303
#>           [,22]     [,23]      [,24]      [,25]      [,26]     [,27]     [,28]
#> 50%   0.7955184 0.7462298 0.07203943 0.15433359 0.11410105 0.8239720 0.9707367
#> 2.5%  0.6447943 0.5871181 0.01426966 0.05776022 0.03127302 0.6940035 0.9132819
#> 97.5% 0.9041839 0.8601275 0.22140719 0.33983482 0.28715958 0.9172799 0.9929861
#>            [,29]     [,30]      [,31]     [,32]     [,33]     [,34]     [,35]
#> 50%   0.07630684 0.4975109 0.08894243 0.4342437 0.2326336 0.8242349 0.5074490
#> 2.5%  0.01462700 0.3055819 0.02153287 0.2720052 0.1101497 0.6942892 0.3398811
#> 97.5% 0.25594563 0.6678843 0.24557049 0.6155872 0.4118606 0.9297443 0.7030852
#>           [,36]      [,37]     [,38]     [,39]     [,40]     [,41]      [,42]
#> 50%   0.6064313 0.11165771 0.5394772 0.9162225 0.9954763 0.8140128 0.13940314
#> 2.5%  0.4132777 0.02800461 0.3709836 0.8183431 0.9767647 0.6721856 0.03025404
#> 97.5% 0.7953888 0.31354238 0.7180647 0.9753907 0.9994735 0.9058306 0.48434179
#>            [,43]     [,44]     [,45]      [,46]     [,47]     [,48]      [,49]
#> 50%   0.15674992 0.5487697 0.3146427 0.14532778 0.1736729 0.3085102 0.10224258
#> 2.5%  0.05591698 0.3661646 0.1747260 0.04834562 0.0666554 0.1658058 0.02912061
#> 97.5% 0.34406715 0.7439020 0.4859011 0.33751244 0.3452784 0.4846868 0.24181522
#>           [,50]
#> 50%   0.9862137
#> 2.5%  0.9481722
#> 97.5% 0.9975378
#>
#> , , 2
#>
#>            [,1]       [,2]      [,3]       [,4]       [,5]        [,6]
#> 50%   0.4736542 0.17194709 0.1771518 0.06797038 0.08060206 0.039547080
#> 2.5%  0.3181201 0.08148157 0.0846982 0.02314778 0.02800707 0.009270794
#> 97.5% 0.6381452 0.33048977 0.3048248 0.16612554 0.21642748 0.117317040
#>            [,7]      [,8]      [,9]     [,10]     [,11]      [,12]     [,13]
#> 50%   0.5817001 0.8239286 0.4377566 0.2462236 0.9408579 0.04866641 0.6440420
#> 2.5%  0.4169014 0.6881213 0.2687047 0.1366549 0.8331366 0.01241666 0.4786770
#> 97.5% 0.7351467 0.9213824 0.6482509 0.4003220 0.9851130 0.14352472 0.7868192
#>            [,14]      [,15]     [,16]     [,17]      [,18]     [,19]      [,20]
#> 50%   0.07082424 0.06024888 0.8592402 0.6908674 0.10139923 0.3384202 0.11555923
#> 2.5%  0.02326044 0.01910796 0.7197961 0.5260593 0.03367737 0.1971119 0.04932052
#> 97.5% 0.16189693 0.15106392 0.9449334 0.8218768 0.26962697 0.5304187 0.22993784
#>           [,21]     [,22]     [,23]      [,24]      [,25]      [,26]     [,27]
#> 50%   0.7188091 0.5866846 0.5673691 0.03112941 0.06675903 0.06217579 0.6043469
#> 2.5%  0.5607820 0.4314250 0.4079196 0.00563805 0.02246378 0.01810538 0.4409057
#> 97.5% 0.8476952 0.7394887 0.7254311 0.10884423 0.16526332 0.17586837 0.7466787
#>           [,28]      [,29]     [,30]      [,31]      [,32]      [,33]     [,34]
#> 50%   0.9082605 0.04057446 0.3463321 0.04379781 0.16751082 0.08901844 0.5190224
#> 2.5%  0.7973459 0.00875059 0.2082241 0.01069318 0.07505429 0.03226402 0.3534028
#> 97.5% 0.9706735 0.14181578 0.5188771 0.13032332 0.29153698 0.18769174 0.6741486
#>           [,35]     [,36]      [,37]     [,38]     [,39]     [,40]     [,41]
#> 50%   0.2374510 0.3891199 0.05495842 0.2182794 0.7741575 0.9806212 0.6504787
#> 2.5%  0.1255596 0.2303668 0.01322168 0.1063200 0.6163521 0.9234726 0.4898891
#> 97.5% 0.3871700 0.5944684 0.16503383 0.3576627 0.8968486 0.9970717 0.7970573
#>            [,42]      [,43]     [,44]      [,45]      [,46]      [,47]
#> 50%   0.07923614 0.06839046 0.2382899 0.15526876 0.05643879 0.09280986
#> 2.5%  0.01917201 0.02199357 0.1167044 0.07543213 0.01613921 0.03419749
#> 97.5% 0.28228030 0.17409766 0.3860662 0.28350565 0.14903339 0.21113675
#>           [,48]      [,49]     [,50]
#> 50%   0.1342233 0.04997618 0.9401651
#> 2.5%  0.0580815 0.01385627 0.8406158
#> 97.5% 0.2468260 0.13065825 0.9847853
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
#>  p-value:    0.1845
#>  Discrepancy statistics for observed data:   549.89 (mean), 18.32 (sd)
#>  Discrepancy statistics for replicated data: 528.41 (mean), 16.67 (sd)
```

The Freeman-Tukey statistic was higher for the replicated data than for
the observed data in 738 of the 4,000 draws. The resulting Bayesian
p-value of 0.1845 gives no clear indication of poor fit for this
statistic.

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
#> 1 1 1e+03 12.85122
#> 2 2 1e+03 16.57130
#> 3 3 1e+03 18.10843
#> 4 1 1e+04 14.29542
#> 5 2 1e+04 17.68532
#> 6 3 1e+04 18.89015
#> 7 1 1e+05 15.10081
#> 8 2 1e+05 18.25134
#> 9 3 1e+05 19.26872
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
#> 1 875000    0.01    5000 1 1250000.00 15.61056
#> 2 875000    0.01    5000 2  375000.00 18.45554
#> 3 875000    0.01    5000 3   83333.33 19.24375
```

Under this budget and these costs, `K = 3` replicates per site gave the
highest estimated utility, with an expected 19.24 species detected per
site. In contrast to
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
#> 1  1 1 1e+03 12.90723
#> 2  2 1 1e+03 18.54986
#> 3  3 1 1e+03 22.04799
#> 4  1 2 1e+03 16.62944
#> 5  2 2 1e+03 22.77631
#> 6  3 2 1e+03 26.26876
#> 7  1 3 1e+03 18.09900
#> 8  2 3 1e+03 24.45152
#> 9  3 3 1e+03 28.02448
#> 10 1 1 1e+04 14.22054
#> 11 2 1 1e+04 20.17987
#> 12 3 1 1e+04 23.78589
#> 13 1 2 1e+04 17.59360
#> 14 2 2 1e+04 23.99379
#> 15 3 2 1e+04 27.52525
#> 16 1 3 1e+04 18.89071
#> 17 2 3 1e+04 25.40829
#> 18 3 3 1e+04 29.07982
#> 19 1 1 1e+05 15.16131
#> 20 2 1 1e+05 21.21883
#> 21 3 1 1e+05 24.89017
#> 22 1 2 1e+05 18.25342
#> 23 2 2 1e+05 24.73391
#> 24 3 2 1e+05 28.34912
#> 25 1 3 1e+05 19.22809
#> 26 2 3 1e+05 25.88946
#> 27 3 3 1e+05 29.66280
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
#> 1  1125000    0.01    5000    5000  5 1 21500000.00 30.54338
#> 2  1125000    0.01    5000    5000 10 1 10250000.00 36.02500
#> 3  1125000    0.01    5000    5000 15 1  6500000.00 38.87791
#> 4  1125000    0.01    5000    5000 20 1  4625000.00 40.83177
#> 5  1125000    0.01    5000    5000 25 1  3500000.00 42.22248
#> 6  1125000    0.01    5000    5000 30 1  2750000.00 43.31534
#> 7  1125000    0.01    5000    5000 35 1  2214285.71 44.10018
#> 8  1125000    0.01    5000    5000 40 1  1812500.00 44.79658
#> 9  1125000    0.01    5000    5000 45 1  1500000.00 45.39116
#> 10 1125000    0.01    5000    5000 50 1  1250000.00 45.85848
#> 11 1125000    0.01    5000    5000  5 2 10500000.00 33.63805
#> 12 1125000    0.01    5000    5000 10 2  4875000.00 39.10884
#> 13 1125000    0.01    5000    5000 15 2  3000000.00 41.92254
#> 14 1125000    0.01    5000    5000 20 2  2062500.00 43.67993
#> 15 1125000    0.01    5000    5000 25 2  1500000.00 44.91001
#> 16 1125000    0.01    5000    5000 30 2  1125000.00 45.71544
#> 17 1125000    0.01    5000    5000 35 2   857142.86 46.36472
#> 18 1125000    0.01    5000    5000 40 2   656250.00 46.87034
#> 19 1125000    0.01    5000    5000 45 2   500000.00 47.24973
#> 20 1125000    0.01    5000    5000 50 2   375000.00 47.58789
#> 21 1125000    0.01    5000    5000  5 3  6833333.33 34.80314
#> 22 1125000    0.01    5000    5000 10 3  3083333.33 40.37803
#> 23 1125000    0.01    5000    5000 15 3  1833333.33 43.10101
#> 24 1125000    0.01    5000    5000 20 3  1208333.33 44.75868
#> 25 1125000    0.01    5000    5000 25 3   833333.33 45.91992
#> 26 1125000    0.01    5000    5000 30 3   583333.33 46.65601
#> 27 1125000    0.01    5000    5000 35 3   404761.90 47.19771
#> 28 1125000    0.01    5000    5000 40 3   270833.33 47.65731
#> 29 1125000    0.01    5000    5000 45 3   166666.67 47.91791
#> 30 1125000    0.01    5000    5000 50 3    83333.33 48.14592
#> 31 1125000    0.01    5000    5000  5 4  5000000.00 35.48282
#> 32 1125000    0.01    5000    5000 10 4  2187500.00 41.06199
#> 33 1125000    0.01    5000    5000 15 4  1250000.00 43.73055
#> 34 1125000    0.01    5000    5000 20 4   781250.00 45.36354
#> 35 1125000    0.01    5000    5000 25 4   500000.00 46.39423
#> 36 1125000    0.01    5000    5000 30 4   312500.00 47.13245
#> 37 1125000    0.01    5000    5000 35 4   178571.43 47.60594
#> 38 1125000    0.01    5000    5000 40 4    78125.00 47.94033
```

Among the 38 designs evaluated under this budget, the highest estimated
utility was 48.15 species detected across the region, with 50 sites and
three replicates per site.
