# The root curve of each row

Rows that share the values the curve's formula reads, other than the
day, share one curve over the root window.

## Usage

``` r
.cd_curve_groups(data, vars)
```

## Arguments

- data:

  Rows of an `epidist_chronodist_model`.

- vars:

  Output of
  [`.cd_curve_vars()`](https://chronodist.epinowcast.org/reference/dot-cd_curve_vars.md).

## Value

An integer vector numbering each row's curve from 1.
