# Probability of entry with no date recorded

The upward pass of the likelihood with every date unrecorded, on days
before the observation time rather than on calendar days. Let `h_e(x)`
be the probability that nothing at or below event `e` is recorded, and
that the entry event has happened if it is there, given that `e` falls
`x` days before the observation time. An event that has happened is
unrecorded with probability `pmiss`, so `h_e(x)` is `pmiss` times the
messages from the children of `e` for `x >= 0`. After the observation
time nothing below `e` has happened, so `h_e(x)` is `0` if the entry
event is at or below `e` and `1` otherwise. Past `depth * (D - 1)` days
every event has happened and `h` at the root no longer changes.

## Usage

``` r
.cd_none_recorded(pars, g, entry, st, D, win)
```

## Arguments

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror`, `pmiss` (`NULL` when not in real time; a vector of draws, or
  a draw by event matrix for per-event missingness), `pgrowth` (`NULL`
  without a growth prior) and `lroot` (`NULL` without a root curve;
  otherwise a draw by day matrix of the log root prior over the root
  window, normalised over it).

- g:

  Group index.

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  In real time the likelihood is divided by the probability that it has
  and that at least one date is recorded (see
  [`.cd_cond_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_cond_lnorm.md)).

- st:

  The tree structure from
  [`.delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-delay_structure.md).

- D:

  Maximum delay.

## Value

The probability for each draw, averaged over the root falling `0` to
`win - 1` days before the observation time.
