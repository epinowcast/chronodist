# Distributional parameters on row `i` in Stan

A parameter the formula fixes is one value rather than a vector.

## Usage

``` r
.edt_dpar_ref(dpars, data)
```

## Arguments

- dpars:

  Parameter names.

- data:

  An `epidist_tree_model`. Its fixed parameters are those of
  [`.edt_fixed()`](https://epidisttree.epinowcast.org/reference/dot-edt_fixed.md).

## Value

Stan expressions, one per parameter.
