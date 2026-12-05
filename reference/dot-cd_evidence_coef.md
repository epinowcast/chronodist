# Coefficients of the evidence each event's record gives

The evidence about an event's true date `t` is
`A * 1(t = date) + B * 1(t <= T) + C * 1(t > T)`, with `T` the
observation time in real time and infinite otherwise.

## Usage

``` r
.cd_evidence_coef(dates, obs, pars, nerr, tlim, entry)
```

## Arguments

- dates:

  Integer vector of recorded dates relative to the anchor, `NA` where
  unrecorded.

- obs:

  Whether each event is recorded.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror`, `pmiss` (`NULL` when not in real time; a vector of draws, or
  a draw by event matrix for per-event missingness), `pgrowth` (`NULL`
  without a growth prior) and `lroot` (`NULL` without a root curve;
  otherwise a draw by day matrix of the log root prior over the root
  window, normalised over it).

- nerr:

  Number of days an erroneous date can take.

- tlim:

  Observation time, or a large number outside real time.

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  In real time the likelihood is divided by the probability that it has
  and that at least one date is recorded (see
  [`.cd_cond_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_cond_lnorm.md)).

## Value

A list of draw by event matrices `A`, `B` and `C`.
