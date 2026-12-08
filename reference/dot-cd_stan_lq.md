# The root curve as Stan code

The log root curves `cd_lq`, one column per curve, each normalised over
the root window, are computed once per log density evaluation and passed
to every slice of the likelihood, so they work with `reduce_sum`
threading. A fixed curve is data. A curve with a formula is the `lroot`
predictor on the rows that hold the days of the window, computed by the
code `brms` writes for it (see
[`.cd_lroot_code()`](https://chronodist.epinowcast.org/reference/dot-cd_lroot_code.md)),
so any term `brms` allows there works. Its intercept is fixed at zero,
as normalising removes it.

## Usage

``` r
.cd_stan_lq(data, formula, family)
```

## Arguments

- data:

  An `epidist_chronodist_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- formula:

  The model formula.

- family:

  The model family.

## Value

A `stanvars` object.
