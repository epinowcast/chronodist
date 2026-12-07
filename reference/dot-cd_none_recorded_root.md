# Probability of entry with no date recorded, given the root's day

The `h` of the root in
[`.cd_none_recorded()`](https://chronodist.epinowcast.org/reference/dot-cd_none_recorded.md),
for the root falling `0` to `L - 1` days before the observation time.

## Usage

``` r
.cd_none_recorded_root(pars, g, entry, st, D, L)
```

## Arguments

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror` and `pmiss` (each a vector of draws, or a draw by event
  matrix when they differ by event), `pgrowth` (`NULL` without a growth
  prior) and `lroot` (`NULL` without a root curve; otherwise a draw by
  day matrix of the log root prior over the root window, normalised over
  it).

- g:

  Group index.

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  The likelihood is divided by the probability that it has and that at
  least one date is recorded (see
  [`.cd_cond_lnorm()`](https://chronodist.epinowcast.org/reference/dot-cd_cond_lnorm.md)).

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://chronodist.epinowcast.org/reference/dot-cd_delay_structure.md).

- D:

  Maximum delay of each delay, from
  [`.cd_limits()`](https://chronodist.epinowcast.org/reference/dot-cd_limits.md).

- L:

  Number of days to compute. From the pathway's reach plus one day on,
  `h` no longer changes.

## Value

A draw by day matrix.
