# Default rows to evaluate a fit at

One row per stratum, from
[`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).

## Usage

``` r
.edt_default_newdata(object, vars = NULL)
```

## Arguments

- object:

  A fit, or a list with its `data` and `formula`.

- vars:

  Variables to stratify by, or `NULL` for those of the model's formulas.

## Value

A data frame with the strata variables first.
