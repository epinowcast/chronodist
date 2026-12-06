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
  err_end = .cd_win_start(tref, win, pars) + win - 1L,
  entry = 0L,
  max_tries = 100L,
  copies = 1L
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
  in the root window, as in the prepared data. `tobs` is `Inf`, or at
  least `.cd_inf_time`, for no truncation. `tref` is the observation
  time under a growth prior and the first day of the window otherwise
  (see
  [`.cd_win_start()`](https://samabbott.co.uk/chronodist/reference/dot-cd_win_start.md)).

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror`, `pmiss` (a vector of draws, or a draw by event matrix for
  per-event missingness), `pgrowth` (`NULL` without a growth prior) and
  `lroot` (`NULL` without a root curve; otherwise a draw by day matrix
  of the log root prior over the root window, normalised over it).

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

- D:

  Maximum delay.

- nerr:

  Number of days an erroneous date can take.

- err_end:

  Last day, relative to the anchor, an erroneous date can take. Defaults
  to the last day of the root window.

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  The likelihood is divided by the probability that it has and that at
  least one date is recorded (see
  [`.cd_cond_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_cond_lnorm.md)).

- max_tries:

  Maximum number of times a draw is redrawn so that it is in the line
  list. Draws still outside it are kept.

- copies:

  Number of individuals with these recorded dates. Each is replicated
  independently for every draw.

## Value

A matrix of replicated recorded dates relative to the anchor, `NA` where
unrecorded, with one row per copy and draw (draws vary fastest) and one
column per event. Its `error` attribute is a logical matrix of the same
shape, `TRUE` where the replicated date is wrong.
