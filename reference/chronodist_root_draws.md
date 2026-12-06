# Posterior draws of the root curve

The prior on the date of the root event fitted with `primary = "curve"`
in
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).
It is the share of root events, usually onsets, on each day of the root
window, among individuals who would be in the line list without
truncation. The draws are in the long format of `tidybayes`.

## Usage

``` r
chronodist_root_draws(object, ndraws = NULL)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- ndraws:

  Number of posterior draws. `NULL` uses all of them. With a subset,
  `.chain` and `.iteration` are `NA`, as in `tidybayes`.

## Value

A data frame with columns `.chain`, `.iteration`, `.draw`, `date` and
`prior`, the probability of the root falling on that date. Each draw's
`prior` sums to one over the root window.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md)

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
#> Aggregated 98 individuals to 94 unique patterns.
#> Compiling Stan program...
#> Start sampling
head(chronodist_root_draws(fit, ndraws = 20))
#>   .chain .iteration .draw       date        prior
#> 1     NA         NA     1 2024-12-02 0.0012829319
#> 2     NA         NA     2 2024-12-02 0.0013025120
#> 3     NA         NA     3 2024-12-02 0.0001043764
#> 4     NA         NA     4 2024-12-02 0.0003033152
#> 5     NA         NA     5 2024-12-02 0.0003941813
#> 6     NA         NA     6 2024-12-02 0.0001525415
# }
```
