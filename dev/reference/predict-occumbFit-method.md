# Predict method for occumbFit class.

Obtain predictions of parameters related to species occupancy and
detection from an `occumbFit` model object.

## Usage

``` r
# S4 method for class 'occumbFit'
predict(
  object,
  newdata = NULL,
  parameter = c("phi", "theta", "psi"),
  scale = c("response", "link"),
  type = c("quantiles", "mean", "samples"),
  output_dataframe = FALSE
)
```

## Arguments

- object:

  An `occumbFit` object.

- newdata:

  An optional `occumbData` object with covariates to be used for
  prediction. If omitted, the fitted covariates are used.

- parameter:

  The parameter to be predicted.

- scale:

  The scale on which the prediction is made. `scale = "response"`
  returns the prediction on the original scale of the parameter.
  `scale = "link"` returns the prediction on the link scale of the
  parameter.

- type:

  The type of prediction. `type = "quantiles"` returns 50% quantile as
  the posterior median of the prediction in addition to 2.5 and 97.5%
  quantiles as the lower and upper limits of the 95% credible interval
  of the prediction. `type = "mean"` returns the posterior mean of the
  prediction. `type = "samples"` returns the posterior samples of the
  prediction.

- output_dataframe:

  If `TRUE`, results are returned in data frame format.

## Value

Predictions are obtained as a matrix or array that can have dimensions
corresponding to statistics (or samples), species, sites, and
replicates. The `dimension` and `label` attributes are added to the
output object to inform these dimensions. The `label` attribute uses
species names from the fitted data and site and replicate names from
`newdata` when supplied, or from the fitted data otherwise. These names
come from the `dimnames` of the sequence read count array `y`, when
available.

When `output_dataframe = TRUE`, the results are returned in data frame
format where the attributes obtained when `output_dataframe = FALSE` are
incorporated into the table.

## Details

Applying [`predict()`](https://rdrr.io/r/stats/predict.html) to an
`occumbFit` object generates predictions for the specified parameter
(`phi`, `theta`, or `psi`) based on the estimated effects and the given
covariates. It is important to recognize that the predictions are
specific to the individual species being modeled since they depend on
the estimated species-specific effects (i.e., `alpha`, `beta`, and
`gamma`; see [the package
vignette](https://fukayak.github.io/occumb/articles/model_specification.html)
for details).

`newdata` must contain the same species in the same order as the fitted
data. [`predict()`](https://rdrr.io/r/stats/predict.html) matches
species by position. If the species names differ, it issues a warning
and uses the names from the fitted data without reordering the species.
All covariates must have the same names, order, and classes as in the
fitted data, including covariates unused by the parameter being
predicted.

For terms such as `scale(x)`, `poly(x, 2)`, and
`splines::ns(x, df = 3)`,
[`predict()`](https://rdrr.io/r/stats/predict.html) uses the centering
and scaling constants, polynomial basis, or spline knots derived from
the data used to fit the model.

Character and factor covariates in `newdata` may contain any subset of
the fitted levels, including a single level. Values may appear in any
order. For factors, the order of the levels returned by
[`levels()`](https://rdrr.io/r/base/levels.html) must be consistent with
their order in the fitted data.

Starting with version 2.0.0,
[`occumb()`](https://fukayak.github.io/occumb/dev/reference/occumb.md)
stores the contrasts used for model fitting. For models fitted with
earlier versions, restore the `options(contrasts = ...)` setting used
when fitting the model before making predictions.
