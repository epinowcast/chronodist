# Observation time of each row of a line list

Observation time of each row of a line list

## Usage

``` r
.cd_obs_time(obs_time, data, date_mat)
```

## Arguments

- obs_time:

  `NULL`, a date, `Inf`, or the name of a column of `data`.

- data:

  The line list.

- date_mat:

  Matrix of recorded dates as integers.

## Value

A numeric vector with one observation time per row, as days since the
epoch, `Inf` for no truncation. With `obs_time = NULL` every row gets
the latest recorded date.
