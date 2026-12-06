# Summarise the true dates of each individual

Summarises the same samples as
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md).
This gives the same outputs as `chronofix`: the posterior probability
that each recorded date is wrong and a posterior for every true date,
including those that are missing or wrong. It also gives the probability
that an unrecorded event has already happened.

## Usage

``` r
chronodist_dates(fit, data, ndraws = 100, thresholds = c(0.05, 0.5, 0.95))
```

## Arguments

- fit:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- data:

  The `epidist_chronodist_model` the model was fitted to, with one row
  per individual. `fit$data` is aggregated to unique patterns, so pass
  the data from
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
  instead.

- ndraws:

  Number of posterior draws to use.

- thresholds:

  Posterior error probabilities above which a recorded date is a
  possible, likely and highly likely error, as in `chronofix`.

## Value

A data frame with one row per individual and event in their group,
giving the recorded date, the posterior probability it is wrong
(`p_error`), the probability the event has happened by the observation
time (`p_happened`, one with `obs_time = Inf`), the posterior median
(`estimate`) and 95% interval of the true date, and a `status`. The true
date of an unrecorded event is summarised over the draws in which it has
happened by the observation time, so an imputed date is never after it.
It is `NA` if the event has not happened in any draw.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_root_draws.md)

## Examples

``` r
# \dontrun{
delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_chronodist(
  100, delays,
  mean = c(3, 5), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
data <- as_epidist_chronodist_model(sim$observed, delays)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal(),
  chains = 2, cores = 2, refresh = 0
)
#> Aggregated 97 individuals to 93 unique patterns.
#> Compiling Stan program...
#> Start sampling
head(chronodist_dates(fit, data))
#>   .row id pathway  event   recorded p_error p_happened   estimate      lower
#> 1    1  1     all  onset 2025-01-22       0          1 2025-01-22 2025-01-22
#> 2    1  1     all report 2025-01-23       0          1 2025-01-23 2025-01-23
#> 3    1  1     all   hosp       <NA>      NA          1 2025-01-26 2025-01-23
#> 4    2  2     all  onset 2025-02-25       0          1 2025-02-25 2025-02-25
#> 5    2  2     all report 2025-02-27       0          1 2025-02-27 2025-02-27
#> 6    2  2     all   hosp 2025-03-06       0          1 2025-03-06 2025-03-06
#>        upper          status
#> 1 2025-01-22         Correct
#> 2 2025-01-23         Correct
#> 3 2025-02-03 Imputed missing
#> 4 2025-02-25         Correct
#> 5 2025-02-27         Correct
#> 6 2025-03-06         Correct
# }
```
