# Posterior draws of each delay

Evaluates every delay's distributional parameters for the rows of
`newdata`. The mean, standard deviation and any quantiles of each
(untruncated) delay distribution are added with
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html),
as for other `epidist` models.

## Usage

``` r
chronodist_delay_draws(fit, newdata = NULL, ndraws = NULL, probs = NULL)
```

## Arguments

- fit:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- newdata:

  Rows to evaluate the parameters at. Defaults to the first row of the
  fitted data, which is enough for an intercept-only model.

- ndraws:

  Number of posterior draws. `NULL` uses all of them.

- probs:

  Optional quantiles of each delay to add, passed to
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
  A column `q50` holds the median, for example.

## Value

A data frame with columns `.row` (the row of `newdata`), `.chain`,
`.iteration`, `.draw`, `delay`, `from`, `to`, `pathway`, `family`, the
delay's distributional parameters in the family's own names (for example
`mu` and `sigma`), `mean`, `sd` and any quantiles. Parameters a delay's
family does not have are `NA`. It has the `chronodist_delay_draws`
class, which gives it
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
#>   .row .chain .iteration .draw           delay  from     to pathway    family
#> 1    1      1         14    14 onset to report onset report     all lognormal
#> 2    1      1         34    34 onset to report onset report     all lognormal
#> 3    1      1         49    49 onset to report onset report     all lognormal
#> 4    1      1         52    52 onset to report onset report     all lognormal
#> 5    1      1         78    78 onset to report onset report     all lognormal
#> 6    1      1         86    86 onset to report onset report     all lognormal
#>          mu     sigma     mean       sd
#> 1 0.7299273 0.7414497 2.731364 2.338175
#> 2 0.9548185 0.5756200 3.066349 1.921872
#> 3 0.8257599 0.6579728 2.835516 2.087074
#> 4 1.0216070 0.6249475 3.376659 2.334068
#> 5 0.9085662 0.4881801 2.794704 1.449789
#> 6 0.9553211 0.5916069 3.096649 2.004624
# }
```
