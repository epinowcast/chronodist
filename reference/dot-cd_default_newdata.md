# Default rows to evaluate a fit at

One row per stratum, from
[`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).

## Usage

``` r
.cd_default_newdata(object)
```

## Arguments

- object:

  A fit, or a list with its `data` and `formula`.

## Value

A data frame with the strata variables first.
