# Whether a fixed parameter value is zero

The one test of whether an offset is fixed at zero, used by the Stan
code and by post-processing, so both skip the same offsets.

## Usage

``` r
.edt_is_zero(x)
```

## Arguments

- x:

  A fixed value, or `NULL` for a parameter that is not fixed.

## Value

`TRUE` or `FALSE`.
