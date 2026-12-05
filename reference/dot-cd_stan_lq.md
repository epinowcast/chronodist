# The root curve as Stan code

The log root curve `cd_lq`, normalised over the root window, is computed
once per log density evaluation and passed to every slice of the
likelihood, so it works with `reduce_sum` threading. A fixed curve is
data. A smooth curve is the `lroot` smooths on the rows that hold the
days of the window, from the basis `brms` builds for them. Its intercept
is left out, as normalising removes it.

## Usage

``` r
.cd_stan_lq(data, formula)
```

## Arguments

- data:

  An `epidist_chronodist_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- formula:

  The model formula.

## Value

A `stanvars` object.
