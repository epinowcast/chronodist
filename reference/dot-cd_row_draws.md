# Long draws of one row's true dates

Long draws of one row's true dates

## Usage

``` r
.cd_row_draws(s, index)
```

## Arguments

- s:

  One row's samples, as passed to `fun` by
  [`.cd_date_rows()`](https://chronodist.epinowcast.org/reference/dot-cd_date_rows.md).

- index:

  The `index` of
  [`.cd_prepare()`](https://chronodist.epinowcast.org/reference/dot-cd_prepare.md)
  for the draws.

## Value

A data frame as returned by
[`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md).
