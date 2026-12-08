# Summarise the true dates of each individual

Summarises the same samples as
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md).
This gives the posterior probability that each recorded date is wrong
and a posterior for every true date, including those that are missing or
wrong. It also gives the probability that an unrecorded event has
already happened.

## Usage

``` r
epidisttree_dates(
  object,
  newdata = NULL,
  ndraws = NULL,
  thresholds = c(0.05, 0.5, 0.95),
  ...
)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_tree_model`.

- newdata:

  The individuals, an `epidist_tree_model` from
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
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

- thresholds:

  Posterior error probabilities above which a recorded date is a
  possible, likely and highly likely error, as in `chronofix`.

- ...:

  Arguments passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `draw_ids` or `re_formula`, as in
  [`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html).

## Value

A `tibble` with one row per individual and event in their group, giving
the recorded date, the posterior probability it is wrong (`p_error`),
the probability the event has happened by the observation time
(`p_happened`, one with `obs_date = Inf`), the posterior median
(`estimate`) and 95% interval of the true date, and a `status`. The true
date of an unrecorded event is summarised over the draws in which it has
happened by the observation time, so an imputed date is never after it.
It is `NA` if the event has not happened in any draw.

## See also

Other postprocess:
[`epidist_delay_family.epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidist_delay_family.epidisttree_family.md),
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md),
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
[`epidisttree_delay_draws`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md),
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
[`epidisttree_linelist()`](https://epidisttree.epinowcast.org/reference/epidisttree_linelist.md),
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md),
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md),
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md),
[`epidisttree_root_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_root_draws.md)

## Examples

``` r
if (FALSE) { # \dontrun{
delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_epidisttree(
  100, delays,
  mean = c(3, 5), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
data <- as_epidist_tree_model(sim$observed, delays)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal(),
  chains = 2, cores = 2, refresh = 0
)
head(epidisttree_dates(fit, data))
} # }
```
