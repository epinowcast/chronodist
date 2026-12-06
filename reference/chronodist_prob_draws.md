# Posterior draws of the error and missingness probabilities

The draws are in the long format of `tidybayes`, with one row per draw
and row of `newdata` and one column per probability.

## Usage

``` r
chronodist_prob_draws(fit, newdata = NULL, ndraws = NULL)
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

## Value

A data frame with columns `.row`, `.chain`, `.iteration`, `.draw`,
`perror` and `pmiss`, or one `pmiss<event>` column per event.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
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
#> 1    1      1          1     1 0.05454910  0.1221195   0.1323795 0.2626364
#> 2    1      1          2     2 0.02367886  0.1762818   0.1243108 0.2640092
#> 3    1      1          3     3 0.02961615  0.1737391   0.1456207 0.2059892
#> 4    1      1          4     4 0.06747369  0.2245526   0.1363338 0.2088844
#> 5    1      1          5     5 0.05873382  0.1755679   0.1698841 0.2323759
#> 6    1      1          6     6 0.04629633  0.2044847   0.1175824 0.1541773
# }
```
