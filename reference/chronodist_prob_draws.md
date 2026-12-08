# Posterior draws of the error and missingness probabilities

Also returns the parameters of an error kernel or mixture. The draws are
in the long format of `tidybayes`, with one row per draw and row of
`newdata` and event, and one column per probability. Each event's
probability is the shared one moved by the event's offset on the logit
scale. Without an offset every event has the shared value.

## Usage

``` r
chronodist_prob_draws(object, newdata = NULL, ndraws = NULL, ...)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- newdata:

  Rows to evaluate the delays at. Defaults to one row per stratum of the
  variables in the model's formulas, from
  [`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).
  The day of the root curve, `root_day`, is left out, as the curve is
  shared by every row.

- ndraws:

  Number of posterior draws. `NULL`, the default, uses all of them. With
  a subset, `.chain` and `.iteration` are `NA`, as in `tidybayes`.

- ...:

  Arguments passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `draw_ids` or `re_formula`, as in
  [`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html).

## Value

A `tibble` with the strata columns of `newdata`, then `.row`, `.chain`,
`.iteration` and `.draw`, then `event`, then `perror` and `pmiss`. With
an error kernel (see
[`chronodist_family()`](https://chronodist.epinowcast.org/reference/chronodist_family.md))
it also has the kernel's scale, `errorscale` for a Laplace kernel and
`errorsd` for a normal kernel, in days. With a mixture it has the weight
of each error family, such as `errorthetauniform` and
`errorthetalaplace`, which sum to one. These are shared by every event.
When no row is censored and the model fixes `pmiss`, the column holds
the fixed value, which the likelihood does not use.

## See also

Other postprocess:
[`chronodist_check_fit()`](https://chronodist.epinowcast.org/reference/chronodist_check_fit.md),
[`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md),
[`chronodist_delay_draws`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md),
[`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md),
[`chronodist_delay_summary_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_summary_draws.md),
[`chronodist_linelist()`](https://chronodist.epinowcast.org/reference/chronodist_linelist.md),
[`chronodist_pathway_draws()`](https://chronodist.epinowcast.org/reference/chronodist_pathway_draws.md),
[`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md),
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
head(chronodist_prob_draws(fit))
} # }
```
