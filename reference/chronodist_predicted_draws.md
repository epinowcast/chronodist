# Posterior predictive draws of the recorded dates

Replicates the recorded dates of every individual in the line list, for
each posterior draw, as the date-level counterpart of
[`tidybayes::add_predicted_draws()`](https://mjskay.github.io/tidybayes/reference/add_predicted_draws.html).
Comparing these replicates with the recorded dates is a posterior
predictive check of the whole observation model: the delays,
missingness, errors and truncation.

## Usage

``` r
chronodist_predicted_draws(object, newdata = NULL, ndraws = NULL)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- newdata:

  Rows to replicate, either the fitted data or an
  `epidist_chronodist_model` from
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).
  Defaults to the fitted data, so every individual in the line list.

- ndraws:

  Number of posterior draws. `NULL` uses all of them. With a subset,
  `.chain` and `.iteration` are `NA`, as in `tidybayes`.

## Value

A data frame in the long format of `tidybayes`, with one row per
individual, event in their pathway and draw. Columns are the strata
columns of `newdata` (the variables in the model's formulas), `.row`
(the row of `newdata`), `.individual` (an individual, numbered across
rows after expanding each by `n`), `pathway`, `event`, `.chain`,
`.iteration`, `.draw`, the `recorded` date, the replicated recorded date
`.prediction` (`NA` where unrecorded) and `error`, whether the
replicated date is wrong (`NA` where unrecorded).

## Details

For each draw, the true date of the root event is drawn from its
posterior given the individual's recorded dates, and the later true
dates are simulated forward from the delays. An event is recorded if it
has happened by the observation time and is not missing, which has
probability `1 - pmiss`. A recorded date is wrong with probability
`perror`, in which case it is uniform over the root window, from
`date_min` to the observation time. As the likelihood is conditioned on
at least one recorded date, so are the replicates. The model is fitted
to unique patterns of recorded dates, so each row is expanded to one
individual per count in `n`.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_root_draws.md)

## Examples

``` r
# \dontrun{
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
#> Compiling Stan program...
#> Start sampling
head(chronodist_predicted_draws(fit, ndraws = 20))
#>   .row .individual pathway event .chain .iteration .draw   recorded .prediction
#> 1    1           1     all onset     NA         NA     1 2025-02-27  2024-12-21
#> 2    1           1     all onset     NA         NA     2 2025-02-27  2025-02-27
#> 3    1           1     all onset     NA         NA     3 2025-02-27  2025-02-27
#> 4    1           1     all onset     NA         NA     4 2025-02-27  2025-02-27
#> 5    1           1     all onset     NA         NA     5 2025-02-27  2025-02-27
#> 6    1           1     all onset     NA         NA     6 2025-02-27  2025-02-27
#>   error
#> 1  TRUE
#> 2 FALSE
#> 3 FALSE
#> 4 FALSE
#> 5 FALSE
#> 6 FALSE
# }
```
