# Posterior draws of the error and missingness probabilities

The draws are in the long format of `tidybayes`, with one row per draw
and row of `newdata` and one column per probability.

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

  Rows to evaluate the parameters at. Defaults to one row per stratum of
  the variables in the model's formulas, from
  [`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).
  The day of the root curve, `root_day`, is left out, as the curve is
  shared by every row.

- ndraws:

  Number of posterior draws. `NULL` uses all of them. With a subset,
  `.chain` and `.iteration` are `NA`, as in `tidybayes`.

## Value

A data frame with the strata columns of `newdata`, then `.row`,
`.chain`, `.iteration`, `.draw`, `perror` and `pmiss`, or one
`pmiss<event>` column per event.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md),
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
#> Aggregated 98 individuals to 97 unique patterns.
#> Compiling Stan program...
#> Start sampling
head(chronodist_prob_draws(fit))
#>   .row .chain .iteration .draw     perror pmissonset pmissreport pmisshosp
#> 1    1      1          1     1 0.02697374  0.1556699   0.1928787 0.1706708
#> 2    1      1          2     2 0.03607559  0.1548250   0.2944701 0.1995692
#> 3    1      1          3     3 0.02484784  0.1098173   0.2395425 0.2238391
#> 4    1      1          4     4 0.02568848  0.1788613   0.2750228 0.1965468
#> 5    1      1          5     5 0.01738179  0.1755503   0.1926549 0.1776218
#> 6    1      1          6     6 0.02055907  0.1722408   0.1828975 0.1845176
# }
```
