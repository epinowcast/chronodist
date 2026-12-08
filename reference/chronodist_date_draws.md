# Posterior draws of the true dates of each individual

For each posterior draw, samples each individual's true event dates and
whether each recorded date is wrong, given the delays, error and
missingness probabilities of that draw. The draws are in the long format
of `tidybayes`.
[`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md)
summarises the same samples.

## Usage

``` r
chronodist_date_draws(object, newdata = NULL, ndraws = NULL, ...)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- newdata:

  The individuals, an `epidist_chronodist_model` from
  [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md)
  with one row per individual. `NULL`, the default, uses the data the
  model was fitted to. These are aggregated to unique patterns of
  recorded dates, so each row is expanded to one individual per count,
  numbered in order.

- ndraws:

  Number of posterior draws. `NULL`, the default, uses all of them, as
  in `epidist`. The time taken and the size of the output grow with the
  number of draws times the number of individuals, so give a smaller
  number for a large line list. With a subset, `.chain` and `.iteration`
  are `NA`, as in `tidybayes`.

- ...:

  Arguments passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `draw_ids` or `re_formula`, as in
  [`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html).

## Value

A `tibble` with one row per individual, event in their group and draw.
Columns are `.row` (the individual's row), `.chain`, `.iteration`,
`.draw`, `id` (the `id` column given to
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md),
or the row), `pathway`, `event`, the `recorded` date, the sampled true
`date` and `error`, whether the recorded date is wrong in that draw
(`NA` if it is unrecorded). A true date after the observation time means
the event has not happened yet.

## See also

Other postprocess:
[`chronodist_check_fit()`](https://chronodist.epinowcast.org/reference/chronodist_check_fit.md),
[`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md),
[`chronodist_delay_draws`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md),
[`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md),
[`chronodist_delay_summary_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_summary_draws.md),
[`chronodist_linelist()`](https://chronodist.epinowcast.org/reference/chronodist_linelist.md),
[`chronodist_pathway_draws()`](https://chronodist.epinowcast.org/reference/chronodist_pathway_draws.md),
[`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md),
[`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://chronodist.epinowcast.org/reference/chronodist_root_draws.md),
[`epidist_delay_family.chronodist_family()`](https://chronodist.epinowcast.org/reference/epidist_delay_family.chronodist_family.md)

## Examples

``` r
if (FALSE) { # \dontrun{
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
head(chronodist_date_draws(fit, data, ndraws = 20))
} # }
```
