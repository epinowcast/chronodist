# Posterior draws of the root curve

The prior on the date of the root event fitted with `primary = "curve"`
in
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).
It is the share of root events, usually onsets, on each day of the root
window, among individuals who would be in the line list without
truncation. The draws are in the long format of `tidybayes`.

## Usage

``` r
chronodist_root_draws(fit, ndraws = NULL)
```

## Arguments

- fit:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- ndraws:

  Number of posterior draws. `NULL` uses all of them.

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
#> Aggregated 98 individuals to 97 unique patterns.
#> Compiling Stan program...
#> Start sampling
head(chronodist_root_draws(fit, ndraws = 20))
#>   .chain .iteration .draw       date        prior
#> 1      1        170   170 2024-12-02 0.0005293710
#> 2      1        355   355 2024-12-02 0.0002335310
#> 3      1        786   786 2024-12-02 0.0001251907
#> 4      1        866   866 2024-12-02 0.0004071313
#> 5      1        925   925 2024-12-02 0.0010490844
#> 6      1        971   971 2024-12-02 0.0002995648
# }
```
