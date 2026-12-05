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

## Examples

``` r
draws <- data.frame(
  delay = rep(c("onset_report", "onset_hosp"), each = 100),
  mean = c(rnorm(100, 3, 0.2), rnorm(100, 5, 0.3)),
  sd = c(rnorm(100, 2, 0.1), rnorm(100, 3, 0.2))
)
summarise_draws_by(draws, by = "delay")
#>          delay variable estimate     q2.5      q50    q97.5
#> 1   onset_hosp     mean 4.988675 4.417363 4.992260 5.536176
#> 2   onset_hosp       sd 2.971981 2.695754 2.977451 3.282347
#> 3 onset_report     mean 3.016812 2.653945 3.010548 3.372194
#> 4 onset_report       sd 2.003640 1.817452 1.998765 2.186425
```
