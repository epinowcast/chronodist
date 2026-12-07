# Replicate the recorded dates of one individual

Draws the true root date from its posterior, simulates the later true
dates forward from the delays and records each event that has happened
by the observation time with probability `1 - pmiss`, or as in
[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md)
when `pmiss` is fixed without truncation. A recorded date is wrong with
probability `perror`, in which case it is uniform over the `ewin` days
ending at `err_end`. Draws with no recorded date, or whose entry event
is after the observation time, are redrawn, up to `max_tries` times, so
that every replicate is in the line list.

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
  err_end = tref + ewin - 1L,
  entry = 0L,
  max_tries = 100L,
  copies = 1L,
  ewin = win
)
```

## Arguments

- dates:

  Integer vector of recorded dates relative to the anchor, `NA` where
  unrecorded.

- g:

  Group index.

- tobs, tref, win:

  Observation time, first day of the root window and number of days in
  it, as in the prepared data. `tobs` is `Inf`, or at least
  `.cd_inf_time`, for no truncation.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror` and `pmiss` (each a vector of draws, or a draw by event
  matrix when they differ by event), `pgrowth` (`NULL` without a growth
  prior) and `lroot` (`NULL` without a root curve; otherwise a draw by
  day matrix of the log root prior over the root window, normalised over
  it).

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay. Each pmf in
  `pars` covers the largest.

- err_end:

  Last day, relative to the anchor, an erroneous date can take. Defaults
  to the last of the `ewin` days from `tref`.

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

- ewin:

  Number of days from `tref` a wrong date can fall on. It is `win`
  unless the row is not truncated, when wrong dates can fall after the
  last possible root.

## Value

A matrix of replicated recorded dates relative to the anchor, `NA` where
unrecorded, with one row per copy and draw (draws vary fastest) and one
column per event. Its `error` attribute is a logical matrix of the same
shape, `TRUE` where the replicated date is wrong.
