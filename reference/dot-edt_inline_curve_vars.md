# Put the values of variables into the formula of a smooth root curve

The curve's basis is built away from the user's environment, so a
variable such as `k` in `s(root_day, k = k)` would not be found there.
Numeric variables found in the formula's environment are replaced by
their values.

## Usage

``` r
.edt_inline_curve_vars(f)
```

## Arguments

- f:

  The `lroot` formula.

## Value

The formula with those variables replaced.
