# Parameters a `chronodist` model fixes

Parameters a `chronodist` model fixes

## Usage

``` r
.cd_fixed(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`. Its `cd_fixed` attribute, set by
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html)
  from the formula, holds the parameters fixed and their values. Without
  it, the defaults of
  [`.cd_fixed_dpars()`](https://samabbott.co.uk/chronodist/reference/dot-cd_fixed_dpars.md)
  are used, as for a formula that frees none.

## Value

A named list of fixed values.
