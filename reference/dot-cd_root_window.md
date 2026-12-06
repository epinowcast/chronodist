# Observation times and root window of a line list

The root window runs from `date_min` to the latest finite observation
time, or to the latest recorded date if that is later. Each row's window
ends at its observation time, or at the end of the whole window without
truncation.

## Usage

``` r
.cd_root_window(data, date_mat, obs_time, date_min, reach)
```

## Arguments

- data:

  The line list, rows with no recorded date dropped.

- date_mat:

  Matrix of recorded dates from
  [`.cd_date_matrix()`](https://samabbott.co.uk/chronodist/reference/dot-cd_date_matrix.md).

- obs_time, date_min:

  As in
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).

- reach:

  The furthest a root can fall before a recorded date, in days.

## Value

A list with `row_obs`, each row's observation time (`Inf` for no
truncation), `inf`, whether it is `Inf`, `row_end`, the end of each
row's window, and `start` and `end`, the first and last days of the
whole window. Days are integers since the epoch.
