# Strata columns of the rows a fit is evaluated at

Strata columns of the rows a fit is evaluated at

## Usage

``` r
.edt_strata_cols(object, newdata)
```

## Arguments

- object:

  A fit, or a list with its `data` and `formula`.

- newdata:

  The rows.

## Value

A data frame of the strata variables in `newdata`, or `NULL` when there
are none.
