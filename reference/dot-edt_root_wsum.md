# Total weight of the root prior over a run of days

Total weight of the root prior over a run of days

## Usage

``` r
.edt_root_wsum(a, b, tref, win, pars)
```

## Arguments

- a, b:

  First and last day.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror` and `pmiss` (each a vector of draws, or a draw by event
  matrix when they differ by event), `pgrowth` (`NULL` without a growth
  prior) and `lroot` (`NULL` without a root curve; otherwise a draw by
  day matrix of the log root prior over the root window, normalised over
  it).

## Value

One total for each draw.
