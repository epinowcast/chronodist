# Summarise one row's true dates

Summarise one row's true dates

## Usage

``` r
.cd_row_summary(s, real_time)
```

## Arguments

- s:

  One row's samples, as passed to `fun` by
  [`.cd_date_rows()`](https://samabbott.co.uk/chronodist/reference/dot-cd_date_rows.md).

- real_time:

  Logical, whether the fit is in real time.

## Value

A data frame as returned by
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
without `status`.
