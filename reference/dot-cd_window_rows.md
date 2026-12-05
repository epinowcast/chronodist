# Rows that hold the days of the root window

One row per day of the root window, with `root_day` from `0` and a
weight `n` of zero, so they add nothing to the likelihood. `brms` builds
the basis of the smooth root curve `lroot` on these rows. Every other
column is copied from the first row, so the rows fall in its stratum and
pathway.

## Usage

``` r
.cd_window_rows(data, W)
```

## Arguments

- data:

  Rows of an `epidist_chronodist_model`.

- W:

  Number of days in the root window.

## Value

A data frame with `W` rows and the columns of `data`.
