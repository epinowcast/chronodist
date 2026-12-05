# Plot corrected dates against recorded dates

A timeline of the corrected line list, with one row per individual and
points coloured by event. Recorded dates kept as they are are filled
circles. A likely error is a grey cross at its recorded date with an
arrow to its estimate. Imputed dates are triangles. Estimates have thin
95% intervals. Events that have probably not happened yet are open
triangles at the observation time, when it is given.

## Usage

``` r
plot_chronodist_dates(dates, ids = NULL, n = 30, obs_time = NULL)
```

## Arguments

- dates:

  Output of
  [`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md).

- ids:

  Individuals to show. Defaults to those with a likely error.

- n:

  Maximum number of individuals to show.

- obs_time:

  Optional observation time, drawn as a dashed line.

## Value

A `ggplot` object.

## See also

Other plot:
[`plot_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_delays.md),
[`plot_chronodist_probs()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_probs.md)
