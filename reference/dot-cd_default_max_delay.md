# Default maximum delay from the recorded delays

Follows
[`epidist::as_epidist_marginal_model()`](https://epidist.epinowcast.org/reference/as_epidist_marginal_model.html),
which treats observation times more than `obs_time_threshold` times the
longest delay as having no truncation. Wrong dates make the longest
recorded delay too long, so the 95th percentile of each delay stands in
for it.

## Usage

``` r
.cd_default_max_delay(date_mat, g, st, obs_time_threshold)
```

## Arguments

- date_mat:

  Matrix of recorded dates as integers, one column per event.

- g:

  Pathway of each row.

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

- obs_time_threshold:

  Ratio of the maximum delay to the longest recorded delay.

## Value

The maximum delay, an integer.
