# The rows of individuals to sample true dates for

The data a model was fitted to are aggregated to unique patterns of
recorded dates, without each row's anchor and observation date. Each row
is expanded to one individual per count in `n`, and the anchor and
observation date are recovered from the row's position in the root
window.

## Usage

``` r
.cd_individual_rows(object, newdata = NULL)
```

## Arguments

- object:

  A fit.

- newdata:

  `NULL` for the fitted data, or an `epidist_chronodist_model` with one
  row per individual.

## Value

An `epidist_chronodist_model` with one row per individual and no
root-window rows.
