# Plot the error and missingness probabilities

Shows the posterior median and credible intervals of the probability
that a recorded date is wrong and, in a real-time fit, that a date is
missing, with
[`ggdist::stat_pointinterval()`](https://mjskay.github.io/ggdist/reference/stat_pointinterval.html).

## Usage

``` r
plot_chronodist_probs(draws, true_values = NULL, .width = c(0.5, 0.9))
```

## Arguments

- draws:

  Output of
  [`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md).

- true_values:

  Optional named numeric vector of true values, such as
  `c(perror = 0.05, pmiss = 0.2)`. They are drawn as hollow points.

- .width:

  Widths of the credible intervals, as in `ggdist`.

## Value

A `ggplot` object.

## See also

Other plot:
[`plot_chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_dates.md),
[`plot_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_delays.md)

## Examples

``` r
# \dontrun{
# Fitting compiles a Stan model, so this is not run on CRAN.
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
#> Aggregated 99 individuals to 66 unique patterns.
#> Compiling Stan program...
#> Error in .fun(model_code = .x1): Boost not found; call install.packages('BH')
plot_chronodist_probs(chronodist_prob_draws(fit))
#> Error: object 'fit' not found
# }
```
