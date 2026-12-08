# Rows that hold the days of the root window

One block of rows per root curve (`cd_curve`), each with one row per day
of the root window, `root_day` from `0` and a weight `n` of zero, so
they add nothing to the likelihood. `brms` evaluates the curve `lroot`
on these rows. Every other column is copied from the first row of the
curve, so the rows fall in its stratum and pathway and carry the values
the curve's formula reads.

## Usage

``` r
.cd_window_rows(data, W)
```

## Arguments

- data:

  Rows of an `epidist_chronodist_model`, with `cd_curve`.

- W:

  Number of days in the root window.

## Value

A data frame with `W` rows per curve and the columns of `data`.
