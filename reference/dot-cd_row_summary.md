# Summarise one row's true dates

Summarise one row's true dates

## Usage

``` r
.cd_row_summary(s)
```

## Arguments

- s:

  One row's samples, as passed to `fun` by
  [`.cd_date_rows()`](https://chronodist.epinowcast.org/reference/dot-cd_date_rows.md).

## Value

A data frame as returned by
[`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md),
without `status`.
