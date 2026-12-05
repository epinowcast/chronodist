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
