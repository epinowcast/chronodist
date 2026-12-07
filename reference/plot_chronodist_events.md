# Plot the recorded dates of each individual

The `chronodist` version of
[`epidist::plot_events()`](https://epidist.epinowcast.org/reference/plot_events.html),
for a line list with several events. Draws one row per individual,
ordered by their earliest recorded date, with a point for each recorded
date coloured by event and a line from the earliest to the latest.
Missing dates are not drawn. A dashed vertical line marks the
observation time when one is given.

## Usage

``` r
plot_chronodist_events(data, obs_time = NULL, by = NULL, n = 200)
```

## Arguments

- data:

  An `epidist_chronodist_model` from
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).

- obs_time:

  The observation time to mark with a dashed vertical line, as a date.
  If `NULL`, the default, no line is drawn.

- by:

  A string naming a column of `data` to colour the individuals by.
  Events then have their own shapes. If `NULL`, the default, events are
  coloured.

- n:

  The maximum number of individuals to draw. Defaults to 200. Use `Inf`
  to draw every individual.

## Value

A `ggplot` object.

## Details

When there are more than `n` individuals, `n` evenly spaced individuals
in that order are drawn, which keeps the shape of the outbreak without
over-plotting. The column named by `by` is kept in the plot data, so the
plot can be faceted by it.

## See also

Other plot:
[`plot.chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/plot.chronodist_delay_draws.md),
[`plot_chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_dates.md),
[`plot_chronodist_probs()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_probs.md)

## Examples

``` r
delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_chronodist(
  100, delays,
  mean = c(3, 5), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
data <- as_epidist_chronodist_model(sim$observed, delays)
#> Using `max_delay` of onsetreport = 19, onsethosp = 25 days, set from the
#> recorded delays. Give `max_delay` to change them, and lower them to fit faster.
#> ℹ 3 of the longest recorded delays are left out, as negative delays show that
#>   wrong dates likely give some of them.
#> ℹ Treating 67 rows as not truncated, as their observation time is at least
#>   their pathway's reach after their latest recorded date.
#> ℹ This does not change the likelihood, as no delay is longer than its
#>   `max_delay`.
#> ℹ Raise `max_delay` to treat fewer rows this way.
plot_chronodist_events(data, n = 50)
```
