# First day of the root window

The window runs from `date_min` to the observation time. Under a growth
prior `tref` is the observation time, so the window starts `win - 1`
days before it. Otherwise `tref` is the first day of the window. Where
the window starts before any root the likelihood can reach, `tref` is
set no later than that (see
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)),
so rows with the same dates share it.

## Usage

``` r
.cd_win_start(tref, win, pars)
```

## Arguments

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror`, `pmiss` (`NULL` when not in real time; a vector of draws, or
  a draw by event matrix for per-event missingness), `pgrowth` (`NULL`
  without a growth prior) and `lroot` (`NULL` without a root curve;
  otherwise a draw by day matrix of the log root prior over the root
  window, normalised over it).

## Value

The first day of the window, relative to the anchor.
