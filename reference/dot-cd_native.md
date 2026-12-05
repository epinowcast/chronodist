# Native parameters of a delay family from its `brms` parameters

Maps the parameters `brms` and `epidist` use, in family order, to the
arguments of the family's R distribution functions.

## Usage

``` r
.cd_native(family, dpars)
```

## Arguments

- family:

  Family name.

- dpars:

  A list of the family's parameters, in family order.

## Value

A named list of arguments.
