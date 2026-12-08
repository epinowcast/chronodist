# Posterior draws of each delay, summarised

The `chronodist` version of
[`epidist::delay_summary_draws()`](https://epidist.epinowcast.org/reference/delay_summary_draws.html).
Builds one row per stratum with
[`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html),
draws each delay's parameters for it as
[`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md)
does, and adds the mean and standard deviation of each (untruncated)
delay distribution, and any quantiles asked for, with
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).

## Usage

``` r
chronodist_delay_summary_draws(
  object,
  newdata = NULL,
  vars = NULL,
  probs = NULL,
  method = c("auto", "analytic", "sample"),
  nsim = 1000,
  ...
)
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

- vars:

  Variables to stratify by, passed to
  [`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).
  Only used when `newdata` is `NULL`. Defaults to the variables in the
  model's formulas.

- probs:

  Optional quantiles of each delay to add, passed to
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
  A column `q50` holds the median, for example.

- method:

  Passed to
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
  `"auto"`, the default, uses the analytic solution when there is one
  and simulates otherwise. `"analytic"` or `"sample"` force one or the
  other.

- nsim:

  Number of delays to simulate per row. Passed to
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html)
  and only used when simulating.

- ...:

  Arguments passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `ndraws`, `draw_ids` or `re_formula`. With a subset of draws,
  `.chain` and `.iteration` are `NA`, as in `tidybayes`.

## Value

The output of
[`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md)
with `mean`, `sd` and one column per element of `probs` added.

## See also

[`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md)
for the parameters alone.

Other postprocess:
[`chronodist_check_fit()`](https://chronodist.epinowcast.org/reference/chronodist_check_fit.md),
[`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md),
[`chronodist_delay_draws`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md),
[`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md),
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
chronodist_delay_summary_draws(fit, probs = c(0.05, 0.95), ndraws = 100)
} # }
```
