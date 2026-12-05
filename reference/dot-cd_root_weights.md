# Root prior weight on each day before the observation time

Root prior weight on each day before the observation time

## Usage

``` r
.cd_root_weights(pars, win)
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

A draw by day matrix of the prior weight of the root falling `0` to
`win - 1` days before the observation time. The weights sum to one
except under a root curve whose window ends after the observation time.
