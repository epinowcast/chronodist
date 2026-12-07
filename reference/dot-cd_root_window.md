# Observation times and root window of a line list

The window runs from `date_min` to the latest finite observation time,
or to the latest recorded date if that is later. Wrong dates can fall on
any day of it. A row's root window ends at its observation time. Without
truncation it ends `margin` days after the 99th percentile of the rows'
first recorded dates, as a root falls on or before its row's first
recorded date unless that date is wrong. The percentile keeps a row
whose every date is wrong and late from moving it, and the margin covers
a first recorded date that is wrong and early.

## Usage

``` r
.cd_root_window(data, date_mat, obs_date, date_min, reach, margin = 0L)
```

## Arguments

- data:

  The line list, rows with no recorded date dropped.

- date_mat:

  Matrix of recorded dates from
  [`.cd_date_matrix()`](https://samabbott.co.uk/chronodist/reference/dot-cd_date_matrix.md).

- obs_date, date_min:

  As in
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).

- reach:

  The furthest a root can fall before a recorded date, in days.

- margin:

  Days the root window runs past the first recorded dates without
  truncation, the longest delay.

## Value

A list with `row_obs`, each row's observation time (`Inf` for no
truncation), `inf`, whether it is `Inf`, `row_end`, the last day a row's
wrong dates can fall on, `row_root_end`, the end of each row's root
window, `start` and `end`, the first and last days of the whole window,
and `root_end`, the last day of any root window. Days are integers since
the epoch.
