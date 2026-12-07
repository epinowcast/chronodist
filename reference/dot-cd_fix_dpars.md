# Fix parameters unless the formula frees them

A parameter in `fixed` is fixed at its value unless the formula gives it
a formula or a value of its own, or a parameter that frees it has a
formula or is fixed at a value other than its default.

## Usage

``` r
.cd_fix_dpars(formula, fixed)
```

## Arguments

- formula:

  The model formula.

- fixed:

  A list as returned by
  [`.cd_fixed_dpars()`](https://samabbott.co.uk/chronodist/reference/dot-cd_fixed_dpars.md).

## Value

The formula, with each parameter it does not free in `pfix`.
