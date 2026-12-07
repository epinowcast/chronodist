# Plot the error and missingness probabilities

Shows the posterior median and credible intervals of the probability
that a recorded date is wrong and that a date is missing, with
[`ggdist::stat_pointinterval()`](https://mjskay.github.io/ggdist/reference/stat_pointinterval.html).
With an error kernel or mixture it also shows the weight of each error
family, as a probability, and the kernel's scale in days in a panel of
its own. When the model fixes `pmiss`, as it does when no row is
truncated, the missingness probability is left out.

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
  `c(perror = 0.05, pmiss = 0.2)`. Name a value for one event as, for
  example, `"pmiss:onset"`. Error-family parameters take their column
  names, such as `errorscale`. They are drawn as hollow points.

- .width:

  Widths of the credible intervals, as in `ggdist`.

## Value

A `ggplot` object.

## See also

Other plot:
[`plot.chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/plot.chronodist_delay_draws.md),
[`plot_chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_dates.md),
[`plot_chronodist_events()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_events.md)

## Examples

``` r
if (FALSE) { # \dontrun{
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
plot_chronodist_probs(chronodist_prob_draws(fit))
} # }
```
