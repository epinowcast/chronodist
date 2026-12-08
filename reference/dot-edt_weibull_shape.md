# Weibull shape from a coefficient of variation

The coefficient of variation falls as the shape rises, so the shape is
the root of its log difference from `cv`. The search is on the log of
the shape and widens until it brackets the root, so it covers every
positive `cv`.

## Usage

``` r
.edt_weibull_shape(cv)
```

## Arguments

- cv:

  Coefficient of variation, above zero.

## Value

The Weibull shape.
