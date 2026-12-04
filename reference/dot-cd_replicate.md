# Replicate the recorded dates of one individual

Draws the true root date from its posterior, simulates the later true
dates forward from the delays and records each event that has happened
by the observation time with probability `1 - pmiss`. A recorded date is
wrong with probability `perror`, in which case it is uniform over the
`nerr` days ending at `err_end`.

## Usage

``` r
.cd_replicate(dates, g, tobs, tref, win, pars, st, D, nerr, err_end = tobs)
```

## Arguments

- dates:

  Integer vector of recorded dates relative to the anchor, `NA` where
  unrecorded.

- g:

  Group index.

- tobs, tref, win:

  Observation time, growth reference time and root window, as in the
  prepared data.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror`, `pmiss` (`NULL` when not in real time; a vector of draws, or
  a draw by event matrix for per-event missingness) and `pgrowth`
  (`NULL` without a growth prior).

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

## Value

A draw by event matrix of replicated recorded dates relative to the
anchor, `NA` where unrecorded.
