# Weight of the root prior on given days

Weight of the root prior on given days

## Usage

``` r
.cd_root_weight(t, tref, win, pars)
```

## Arguments

- t:

  Root dates.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror`, `pmiss` (`NULL` when not in real time; a vector of draws, or
  a draw by event matrix for per-event missingness) and `pgrowth`
  (`NULL` without a growth prior).

## Value

A draw by date matrix.
