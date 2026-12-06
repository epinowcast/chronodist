# Default maximum delay from the recorded delays, as described in [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)

Default maximum delay from the recorded delays, as described in
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)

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
