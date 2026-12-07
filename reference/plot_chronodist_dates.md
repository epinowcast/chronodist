# Plot corrected dates against recorded dates

A timeline of the corrected line list, with one row per individual and
points coloured by event. Recorded dates that are kept are filled
circles. A likely error is a grey cross at its recorded date, with an
arrow to the posterior median of its true date. Imputed dates are
triangles. Medians have thin 95% intervals. Events that have probably
not happened yet are open triangles at the observation time, when it is
given.

## Usage

``` r
plot_chronodist_dates(dates, ids = NULL, n = 30, obs_date = NULL)
```

## Arguments

- dates:

  Output of
  [`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md).

- ids:

  Individuals to show. Defaults to those with a likely error.

- n:

  Maximum number of individuals to show.

- obs_date:

  Optional observation time, drawn as a dashed line.

## Value

A `ggplot` object.

## See also

Other plot:
[`plot.chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/plot.chronodist_delay_draws.md),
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
plot_chronodist_dates(chronodist_dates(fit, data))
} # }
```
