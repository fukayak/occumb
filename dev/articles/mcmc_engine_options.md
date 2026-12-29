# Options for MCMC engines in occumb()

JAGS is the default MCMC engine in
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md).
Users can also choose [NIMBLE](https://r-nimble.org/) (available since
occumb v1.3.0) by setting `engine = "NIMBLE"`.

Starting with occumb v2.0.0, both engines integrate out the latent gamma
variables `r` using a Dirichlet-multinomial likelihood. For the two
datasets described below, this marginalization substantially improved
sampling efficiency in both engines, particularly for parameters whose
chains had mixed slowly in the earlier implementation. It also reduced
the number of iterations needed for burn-in.

NIMBLE allows different sampling algorithms for different parameters.
With the default priors, occumb uses the gradient-based Barker sampler
for `Mu` and a separate slice sampler for each `sigma`. The half-normal
prior is a truncated normal distribution, for which NIMBLE does not
provide the derivatives required by Barker. With the legacy uniform
prior, occumb also uses Barker for `sigma`.

## Benchmarks

We compared JAGS and NIMBLE using the `fish` eDNA dataset included in
occumb and [an aquatic insect eDNA
dataset](https://github.com/fukayak/eDNA_aquatic_insects). We used JAGS
5.0.3 and NIMBLE 1.4.3 with occumb 1.3.0.9003, a development version
that included the marginalization and new default priors introduced in
v2.0.0. For each dataset, we fitted the same model with both engines
using the default priors and ran three chains in parallel. We adjusted
the number of iterations and the thinning interval for each engine to
retain the same number of draws in approximately the same amount of
time.

To measure sampling efficiency, we divided the effective sample size
(ESS) of each parameter by the elapsed time in hours for the entire call
to
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md).
We used R-hat (`Rhat`) to assess convergence. We excluded `pi` and `z`
from both the ESS and R-hat summaries.

### Fish dataset

For the fish dataset, we specified `formula_psi = ~riverbank` and
`formula_phi_shared = ~mismatch`. We used `n.burnin = 5000`,
`n.thin = 40`, and `n.iter = 405000` for JAGS, and `n.burnin = 10000`,
`n.thin = 90`, and `n.iter = 910000` for NIMBLE. Both engines retained
10,000 draws per chain.

![Distribution of ESS per hour for the fish model by MCMC
engine](images/ess_fish.png)![Distribution of R-hat for the fish model
by MCMC engine](images/rhat_fish.png)

| MCMC engine | Mean ESS per hour | Minimum ESS per hour | Maximum R-hat |
|:------------|------------------:|---------------------:|--------------:|
| JAGS        |          2152.748 |              330.692 |         1.003 |
| NIMBLE      |          1503.605 |               63.149 |         1.008 |

The mean ESS per hour with JAGS was 1.4 times that with NIMBLE. For the
minimum ESS per hour, the ratio was 5.2. The R-hat values were very
close to 1 for both engines, but JAGS had lower values overall.

### Aquatic insects dataset

For the aquatic insect dataset, we specified
`formula_phi_shared = ~ order + mismatch` and
`formula_theta_shared = ~ order + vol`. We used `n.burnin = 5000`,
`n.thin = 37`, and `n.iter = 190000` for JAGS, and `n.burnin = 10000`,
`n.thin = 62`, and `n.iter = 320000` for NIMBLE. Both engines retained
5,000 draws per chain.

![Distribution of ESS per hour for the aquatic insect model by MCMC
engine](images/ess_insects.png)![Distribution of R-hat for the aquatic
insect model by MCMC engine](images/rhat_insects.png)

| MCMC engine | Mean ESS per hour | Minimum ESS per hour | Maximum R-hat |
|:------------|------------------:|---------------------:|--------------:|
| JAGS        |           617.253 |               79.433 |         1.001 |
| NIMBLE      |           520.408 |               20.017 |         1.007 |

For this dataset, the ratios of JAGS to NIMBLE were 1.2 for the mean ESS
per hour and 4.0 for the minimum. The R-hat values showed the same
pattern as in the fish dataset.

## Conclusion

In these two examples, JAGS achieved higher mean and minimum ESS per
hour than NIMBLE. We note that both engines largely benefited from
marginalization (results not shown) and can sample efficiently. Sampling
efficiency may depend on the data and the model; to choose an engine for
your analysis, you may want to check convergence and compare ESS per
hour for the parameters of interest using your own data and model.
