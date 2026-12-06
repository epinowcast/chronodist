# Posterior draws of each delay

Evaluates every delay's distributional parameters for the rows of
`newdata`. The mean, standard deviation and any quantiles of each
(untruncated) delay distribution are added with
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html),
as for other `epidist` models.

## Usage

``` r
chronodist_delay_draws(object, newdata = NULL, ndraws = NULL, probs = NULL)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- newdata:

  Rows to evaluate the parameters at. Defaults to one row per stratum of
  the variables in the model's formulas, from
  [`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).
  The day of the root curve, `root_day`, is left out, as the curve is
  shared by every row.

- ndraws:

  Number of posterior draws. `NULL` uses all of them.

- probs:

  Optional quantiles of each delay to add, passed to
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
  A column `q50` holds the median, for example.

## Value

A data frame with the strata columns of `newdata` (the variables in the
model's formulas), then `.row` (the row of `newdata`), `.chain`,
`.iteration`, `.draw`, `delay`, `from`, `to`, `delay_pathways` (the
pathways the delay applies to), `family`, the delay's distributional
parameters in the family's own names (for example `mu` and `sigma`),
`mean`, `sd` and any quantiles. Parameters a delay's family does not
have are `NA`. It has the `chronodist_delay_draws` class, which gives it
[plot()](https://samabbott.co.uk/chronodist/reference/plot.chronodist_delay_draws.md)
and `autoplot()` methods.

## Details

The draws are in the long format of `tidybayes`, with one row per draw,
row of `newdata` and delay, so they work with `tidybayes` and `ggdist`
summaries such as
[`ggdist::median_qi()`](https://mjskay.github.io/ggdist/reference/point_interval.html).

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md),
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
#> Aggregated 100 individuals to 98 unique patterns.
#> Compiling Stan program...
#> Start sampling
draws <- chronodist_delay_draws(fit, ndraws = 100)
head(draws)
#>   .row .chain .iteration .draw           delay  from     to delay_pathways
#> 1    1      1         14    14 onset to report onset report            all
#> 2    1      1         34    34 onset to report onset report            all
#> 3    1      1         49    49 onset to report onset report            all
#> 4    1      1         52    52 onset to report onset report            all
#> 5    1      1         78    78 onset to report onset report            all
#> 6    1      1         86    86 onset to report onset report            all
#>      family        mu     sigma     mean       sd
#> 1 lognormal 0.9795603 0.5435485 3.087256 1.809996
#> 2 lognormal 0.9948241 0.4810847 3.036014 1.549310
#> 3 lognormal 0.8717250 0.6295504 2.915064 2.032963
#> 4 lognormal 0.8721429 0.6700368 2.994022 2.253815
#> 5 lognormal 0.9785907 0.4927505 3.004143 1.574863
#> 6 lognormal 0.9213974 0.6434759 3.090794 2.213643
# }
```
