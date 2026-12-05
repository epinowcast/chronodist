# Plot the posterior delay distributions

Plots each delay's continuous density, before daily censoring, in one
panel per delay and pathway. Each panel is drawn by `epidist`'s
`autoplot()` method for delay draws (`type = "delay"`), so it has the
same style and arguments as other `epidist` models.

## Usage

``` r
plot_chronodist_delays(
  draws,
  true_values = NULL,
  by = NULL,
  ndraws = NULL,
  probs = c(0.05, 0.95),
  max_delay = NULL
)
```

## Arguments

- draws:

  Output of
  [`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md).

- true_values:

  Optional data frame with columns `delay`, `mean` and `sd`, such as the
  values used to simulate the data. The true density is drawn as a
  dashed line in every panel, in the family of the fitted delay.

- by:

  Optional columns of `draws` to colour by. Defaults to `.row` when
  `draws` has more than one row of `newdata`.

- ndraws:

  Number of draws to show as lines. `NULL`, the default, shows the
  median and a credible interval instead.

- probs:

  Lower and upper quantiles of the credible interval.

- max_delay:

  Largest delay to show. Defaults to the posterior median of each
  delay's 99th percentile.

## Value

A `ggplot` object.

## See also

Other plot:
[`plot_chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_dates.md),
[`plot_chronodist_probs()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_probs.md)

## Examples

``` r
# \dontrun{
# Fitting compiles a Stan model, so this is not run on CRAN.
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
#> Aggregated 99 individuals to 63 unique patterns.
#> Compiling Stan program...
#> Error in .fun(model_code = .x1): Boost not found; call install.packages('BH')
plot_chronodist_delays(chronodist_delay_draws(fit))
#> Error: object 'fit' not found
# }
```
