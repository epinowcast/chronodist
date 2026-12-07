# Posterior draws of the error and missingness probabilities

Also returns the parameters of an error kernel or mixture. The draws are
in the long format of `tidybayes`, with one row per draw and row of
`newdata` and one column per probability. Each event's probability is
the shared one moved by the event's offset on the logit scale. When the
formula frees an offset, each draw and row has one row per event.

## Usage

``` r
chronodist_prob_draws(object, newdata = NULL, ndraws = NULL)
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

  Number of posterior draws. `NULL` uses all of them. With a subset,
  `.chain` and `.iteration` are `NA`, as in `tidybayes`.

## Value

A `tibble` with the strata columns of `newdata`, then `.row`, `.chain`,
`.iteration` and `.draw`, then `event` when the formula frees an offset,
then `perror` and `pmiss`. With an error kernel (see
[`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md))
it also has the kernel's scale, `errorscale` for a Laplace kernel and
`errorsd` for a normal kernel, in days. With a mixture it has the weight
of each error family, such as `errorthetauniform` and
`errorthetalaplace`, which sum to one. These are shared by every event.
`pmiss` is left out when no row is truncated and the model fixes it for
every event.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_delay_parameter_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_parameter_draws.md),
[`chronodist_delay_summary_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_summary_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md),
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
head(chronodist_prob_draws(fit))
} # }
```
