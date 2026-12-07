# Distributional parameters on row `i` in Stan

A parameter the formula fixes is one value rather than a vector.

## Usage

``` r
.cd_dpar_ref(dpars, data)
```

## Arguments

- dpars:

  Parameter names.

- data:

  An `epidist_chronodist_model`. Its fixed parameters are those of
  [`.cd_fixed()`](https://chronodist.epinowcast.org/reference/dot-cd_fixed.md).

## Value

Stan expressions, one per parameter.
