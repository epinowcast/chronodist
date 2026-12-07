# Default maximum delay of each delay from the recorded delays

As described in
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md).

## Usage

``` r
.cd_default_max_delay(date_mat, g, st, obs_time_threshold, names)
```

## Arguments

- date_mat:

  Matrix of recorded dates as integers, one column per event.

- g:

  Pathway of each row.

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://chronodist.epinowcast.org/reference/dot-cd_delay_structure.md).

- obs_time_threshold:

  Ratio of the maximum delay to the 95th percentile of the recorded
  values of each delay.

- names:

  The delay names.

## Value

A named integer vector with one maximum delay per delay.
