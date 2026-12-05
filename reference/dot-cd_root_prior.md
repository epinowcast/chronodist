# Root event prior on a grid of days

Flat over the root window, exponential growth at rate `pgrowth`, or the
root curve `lroot`, the log prior of each day of the root window. The
root cannot fall before the window, which starts on `date_min` (see
[`.cd_win_start()`](https://samabbott.co.uk/chronodist/reference/dot-cd_win_start.md)).

## Usage

``` r
.cd_root_prior(days, tref, win, pars)
```

## Arguments

- days:

  Days relative to the anchor.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror`, `pmiss` (`NULL` when not in real time; a vector of draws, or
  a draw by event matrix for per-event missingness), `pgrowth` (`NULL`
  without a growth prior) and `lroot` (`NULL` without a root curve;
  otherwise a draw by day matrix of the log root prior over the root
  window, normalised over it).

## Value

A draw by day matrix of prior probabilities.
