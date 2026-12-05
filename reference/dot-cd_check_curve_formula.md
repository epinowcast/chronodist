# Check the formula of a smooth root curve

The curve is computed once on the days of its window from the smooths'
basis (see
[`.cd_stan_lq()`](https://samabbott.co.uk/chronodist/reference/dot-cd_stan_lq.md)),
so it takes only smooths of `root_day`.

## Usage

``` r
.cd_check_curve_formula(f)
```

## Arguments

- f:

  The `lroot` formula.

## Value

`NULL`, invisibly. Errors otherwise.
