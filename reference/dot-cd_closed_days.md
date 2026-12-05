# Root days on which the closed-form messages vary

Below every recorded date by more than the deepest path, and outside a
path's length of the observation time, every message to the root is
constant. Those runs are summed in closed form.

## Usage

``` r
.cd_closed_days(lo, tc, min_obs, max_obs, tlim, depth, D, real_time)
```

## Arguments

- lo, tc:

  First and last day the root can take.

- min_obs, max_obs:

  Earliest and latest recorded dates.

- tlim:

  Observation time.

- depth:

  Depth of the tree.

- D:

  Maximum delay.

- real_time:

  Whether the observation time truncates.

## Value

A list with `days`, the days to sum one by one, and `runs`, a two-column
matrix of first and last days of constant runs.
