# Upward pass of the `chronodist` likelihood for one individual

An R version of the Stan likelihood on a daily grid that spans the whole
root window, vectorised over draws. Every node, leaves included, is
convolved on the grid, which makes it an independent check of the closed
forms used in Stan. The beliefs it returns are used to sample the true
dates.

## Usage

``` r
.cd_upward(dates, g, tobs, tref, win, pars, st, D, entry = 0L, ewin = win)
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

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  The likelihood is divided by the probability that it has and that at
  least one date is recorded (see
  [`.cd_cond_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_cond_lnorm.md)).

- ewin:

  Number of days from `tref` a wrong date can fall on. It is `win`
  unless the row is not truncated, when wrong dates can fall after the
  last possible root.

## Value

A list with the log-likelihood per draw, the log normalising constant it
was divided by (see
[`.cd_cond_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_cond_lnorm.md)),
the grid and the beliefs.
