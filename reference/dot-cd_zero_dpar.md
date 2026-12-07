# Whether a parameter of a `brmsprep` is fixed at zero

`brms` keeps a parameter the formula fixes as its value, and one it
estimates as a list, as tested by
[`.cd_is_zero()`](https://samabbott.co.uk/chronodist/reference/dot-cd_is_zero.md).

## Usage

``` r
.cd_zero_dpar(dpar, prep)
```

## Arguments

- dpar:

  Parameter name.

- prep:

  A `brmsprep` object.

## Value

`TRUE` or `FALSE`. Errors if `prep` lacks the parameter.
