# Summarise draws of delays or other quantities

Summarise draws of delays or other quantities

## Usage

``` r
summarise_draws_by(
  draws,
  vars = c("mean", "sd"),
  by = c(".row", "delay", "pathway"),
  probs = c(0.025, 0.5, 0.975)
)
```

## Arguments

- draws:

  A data frame of draws, such as from
  [`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md).

- vars:

  Columns to summarise.

- by:

  Columns to group by.

- probs:

  Quantiles to report.

## Value

A data frame with the mean and quantiles of each variable.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_root_draws.md)
