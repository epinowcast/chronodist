# Log probability that an individual is in the line list

The normalising constant of the likelihood of one individual. An
individual is in the line list only if their entry event has happened by
the observation time and at least one of their dates is recorded. Its
probability is that of entry (see
[`.cd_entry_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_entry_lnorm.md))
less that of entry with nothing recorded (see
[`.cd_none_recorded()`](https://samabbott.co.uk/chronodist/reference/dot-cd_none_recorded.md)).
Both average over the root prior, so they depend on the delays, the
missingness and the growth rate only, and are the same for every
individual in a stratum and pathway. Without truncation every event has
happened, so the probability is that of at least one recorded date.

## Usage

``` r
.cd_cond_lnorm(pars, g, entry, st, D, win, tobs)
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
  least one date is recorded (see `.cd_cond_lnorm()`).

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay. Each pmf in
  `pars` covers the largest.

## Value

The log probability for each draw.
