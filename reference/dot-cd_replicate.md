# Replicate the recorded dates of one individual

Draws the true root date from its posterior, simulates the later true
dates forward from the delays and records each event that has happened
by the observation time with probability `1 - pmiss`. A recorded date is
wrong with probability `perror`, in which case it is uniform over the
`nerr` days ending at `err_end`. Draws with no recorded date, or whose
entry event is after the observation time, are redrawn, up to
`max_tries` times, so that every replicate is in the line list.

## Usage

``` r
.cd_replicate(
  dates,
  g,
  tobs,
  tref,
  win,
  pars,
  st,
  D,
  nerr,
  err_end = tobs,
  entry = 0L,
  max_tries = 100L
)
```

## Arguments

- dates:

  Integer vector of recorded dates relative to the anchor, `NA` where
  unrecorded.

- g:

  Group index.

- tobs, tref, win:

  Observation time, reference time of the root prior and number of days
  in the root window, as in the prepared data. `tref` is the observation
  time under a growth prior and the first day of the window otherwise
  (see
  [`.cd_win_start()`](https://samabbott.co.uk/chronodist/reference/dot-cd_win_start.md)).

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror`, `pmiss` (`NULL` when not in real time; a vector of draws, or
  a draw by event matrix for per-event missingness), `pgrowth` (`NULL`
  without a growth prior) and `lroot` (`NULL` without a root curve;
  otherwise a draw by day matrix of the log root prior over the root
  window, normalised over it).

- st:

  The tree structure from
  [`.delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-delay_structure.md).

- D:

  Maximum delay.

- nerr:

  Number of days an erroneous date can take.

- err_end:

  Last day, relative to the anchor, an erroneous date can take. Defaults
  to `tobs`, which is only right when `tobs` is not capped (see
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)).

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  In real time the likelihood is divided by the probability that it has
  and that at least one date is recorded (see
  [`.cd_cond_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_cond_lnorm.md)).

- max_tries:

  Maximum number of times a draw is redrawn so that it is in the line
  list. Draws still outside it are kept.

## Value

A draw by event matrix of replicated recorded dates relative to the
anchor, `NA` where unrecorded.
