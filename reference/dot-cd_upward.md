# Upward pass of the `chronodist` likelihood for one individual

An R version of the Stan likelihood on a daily grid that spans the whole
root window, vectorised over draws. Every node, leaves included, is
convolved on the grid, which makes it an independent check of the closed
forms used in Stan. The beliefs it returns are used to sample the true
dates.

## Usage

``` r
.cd_upward(dates, g, tobs, tref, win, pars, st, D, nerr, entry = 0L)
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

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  The likelihood is divided by the probability that it has and that at
  least one date is recorded (see
  [`.cd_cond_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_cond_lnorm.md)).

## Value

A list with the log-likelihood per draw, the log normalising constant it
was divided by (see
[`.cd_cond_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_cond_lnorm.md)),
the grid and the beliefs.
