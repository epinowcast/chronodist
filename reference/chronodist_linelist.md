# Imputed line lists

There is no single corrected line list, only a posterior over the true
dates. Each imputed line list is one joint posterior draw of every
person's true dates, so the delays within a person are consistent. Run
the analysis on each imputation and pool the results, for example with
Rubin's rules as in `mice::pool()`.

## Usage

``` r
chronodist_linelist(object, data, m = 10, summary = c("none", "median"), ...)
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

- m:

  Number of imputations, each from a different posterior draw. If the
  fit has fewer draws, it warns and uses all of them.

- summary:

  `"none"`, the default, for `m` imputed line lists, or `"median"` for a
  single best guess.

- ...:

  With `summary = "median"`, passed to
  [`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
  for example `ndraws`.

## Value

By default a data frame in long format with one row per imputation and
person. Columns are `.imputation`, `.chain`, `.iteration`, `.draw`,
`id`, `pathway` and one date column per event. With `summary = "median"`
a data frame with one row per person and, for each event, the corrected
date and its status.

## Details

An unrecorded event that has not happened by the observation time in a
draw stays `NA` in that imputation.

`summary = "median"` instead returns a single best guess in the style of
`chronofix_linelist()`. Recorded dates are kept unless they are highly
likely errors, in which case the posterior median true date replaces
them. Missing dates are imputed with the posterior median when the event
has probably happened. This understates the uncertainty, so it warns.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_delay_parameter_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_parameter_draws.md),
[`chronodist_delay_summary_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_summary_draws.md),
[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_root_draws.md),
[`epidist_delay_family.chronodist_family()`](https://samabbott.co.uk/chronodist/reference/epidist_delay_family.chronodist_family.md)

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
head(chronodist_linelist(fit, data, m = 5))
chronodist_linelist(fit, data, summary = "median")
} # }
```
