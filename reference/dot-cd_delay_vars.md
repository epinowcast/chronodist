# Covariates each delay's pmf depends on

The covariates of the formulas of the delay's own parameters, and with
`primary = "expgrowth"` those of `pgrowth`, which shapes every pmf. A
non-linear formula takes every covariate.

## Usage

``` r
.cd_delay_vars(data, formula, covs)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

- formula:

  The model formula.

- covs:

  Every covariate of the model.

## Value

A list with the covariates of each delay.
