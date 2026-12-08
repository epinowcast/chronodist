# Posterior draws of the pathway probabilities

The probability of each pathway, from the `ppath` parameters, in the
long format of `tidybayes`, with one row per draw, row of `newdata` and
pathway. Each `ppath` parameter is the log-odds of its pathway against
the first, so the probabilities are a softmax and sum to one. They are
in the model when some row has more than one possible pathway, or the
formula names a `ppath` parameter (see
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md)).
Covariates of the `ppath` formulas are taken from `newdata`.

## Usage

``` r
chronodist_pathway_draws(object, newdata = NULL, ndraws = NULL, ...)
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
`.iteration` and `.draw`, then `pathway` and `prob`.

## See also

Other postprocess:
[`chronodist_check_fit()`](https://chronodist.epinowcast.org/reference/chronodist_check_fit.md),
[`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md),
[`chronodist_delay_draws`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md),
[`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md),
[`chronodist_delay_summary_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_summary_draws.md),
[`chronodist_linelist()`](https://chronodist.epinowcast.org/reference/chronodist_linelist.md),
[`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md),
[`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://chronodist.epinowcast.org/reference/chronodist_root_draws.md),
[`epidist_delay_family.chronodist_family()`](https://chronodist.epinowcast.org/reference/epidist_delay_family.chronodist_family.md)

## Examples

``` r
if (FALSE) { # \dontrun{
delays <- chronodist_delays(
  c("onset", "onset"), c("death", "recovery"),
  pathway = list("died", "recovered")
)
sim <- simulate_chronodist(
  200, delays,
  mean = c(10, 15), sd = c(4, 5),
  pathway_probs = c(died = 0.2, recovered = 0.8),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
  obs_date = as.Date("2025-03-01")
)
# Only a recorded outcome tells the pathway.
obs <- sim$observed
obs$pathway <- ifelse(
  !is.na(obs$death), "died", ifelse(!is.na(obs$recovery), "recovered", NA)
)
data <- as_epidist_chronodist_model(
  obs, delays,
  pathway = "pathway", obs_date = as.Date("2025-03-01")
)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal(),
  chains = 2, cores = 2, refresh = 0
)
head(chronodist_pathway_draws(fit))
} # }
```
