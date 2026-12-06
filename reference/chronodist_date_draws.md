# Posterior draws of the true dates of each individual

For each posterior draw, samples each individual's true event dates and
whether each recorded date is wrong, given the delays, error and
missingness probabilities of that draw. The draws are in the long format
of `tidybayes`.
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
summarises the same samples.

## Usage

``` r
chronodist_date_draws(object, data, ndraws = 100)
```

## Arguments

- object:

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

  Number of posterior draws to use. With a subset, `.chain` and
  `.iteration` are `NA`, as in `tidybayes`.

## Value

A data frame with one row per individual, event in their group and draw.
Columns are `.row`, `id`, `pathway`, `event`, `.chain`, `.iteration`,
`.draw`, the `recorded` date, the sampled true `date` and `error`,
whether the recorded date is wrong in that draw (`NA` if it is
unrecorded). A true date after the observation time means the event has
not happened yet.

## See also

Other postprocess:
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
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
#> Compiling Stan program...
#> Start sampling
head(chronodist_date_draws(fit, data, ndraws = 20))
#>   .row id pathway event .chain .iteration .draw   recorded       date error
#> 1    1  1     all onset     NA         NA     1 2025-01-06 2025-01-06 FALSE
#> 2    1  1     all onset     NA         NA     2 2025-01-06 2025-01-06 FALSE
#> 3    1  1     all onset     NA         NA     3 2025-01-06 2025-01-06 FALSE
#> 4    1  1     all onset     NA         NA     4 2025-01-06 2025-01-06 FALSE
#> 5    1  1     all onset     NA         NA     5 2025-01-06 2025-01-06 FALSE
#> 6    1  1     all onset     NA         NA     6 2025-01-06 2025-01-06 FALSE
# }
```
