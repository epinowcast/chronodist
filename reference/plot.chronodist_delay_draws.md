# Plot posterior delay draws

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
`autoplot()` methods for the draws from
[`chronodist_delay_parameter_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_parameter_draws.md)
or
[`chronodist_delay_summary_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_summary_draws.md).
Each delay and pathway gets its own panel, drawn by `epidist`'s
[plot()](https://epidist.epinowcast.org/reference/plot.epidist_delay_draws.html)
method for delay draws in the delay's family, so the plots have the same
style and arguments as other `epidist` models.

## Usage

``` r
# S3 method for class 'chronodist_delay_draws'
plot(x, ...)

# S3 method for class 'chronodist_delay_draws'
autoplot(
  object,
  type = c("parameters", "delay"),
  true_values = NULL,
  by = NULL,
  ...
)
```

## Arguments

- x, object:

  Output of
  [`chronodist_delay_summary_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_summary_draws.md)
  or
  [`chronodist_delay_parameter_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_parameter_draws.md).

- ...:

  Passed to `epidist`'s method, for example `ndraws`, `probs` and
  `max_delay`.

- type:

  `"parameters"` or `"delay"`, as in `epidist`.

- true_values:

  Optional data frame with columns `delay`, `mean` and `sd`, such as the
  values used to simulate the data. They are drawn as dashed lines in
  the panels of the delays they give. `epidist`'s plot takes a named
  vector of parameters for its one delay, while this takes one row per
  delay.

- by:

  Optional columns of the draws to colour by. Defaults to `.row` when
  the draws have more than one row of `newdata`.

## Value

A `ggplot` object.

## Details

`type = "parameters"`, the default, draws the posterior density of each
delay's distributional parameters, mean and standard deviation.
`type = "delay"` draws each delay's continuous density, before daily
censoring.

## See also

Other plot:
[`plot_chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_dates.md),
[`plot_chronodist_events()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_events.md),
[`plot_chronodist_probs()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_probs.md)

## Examples

``` r
if (FALSE) { # \dontrun{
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
draws <- chronodist_delay_summary_draws(fit)
plot(draws)
plot(draws, type = "delay")
} # }
```
