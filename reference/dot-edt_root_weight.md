# Weight of the root prior on given days

The root prior is flat over the root window, grows at rate `pgrowth`
towards its last day, or follows the root curve `lroot`, the log prior
of each day of the window. It is zero outside the window.

## Usage

``` r
.edt_root_weight(t, tref, win, pars)
```

## Arguments

- t:

  Days relative to the anchor.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror` and `pmiss` (each a vector of draws, or a draw by event
  matrix when they differ by event), `pgrowth` (`NULL` without a growth
  prior) and `lroot` (`NULL` without a root curve; otherwise a draw by
  day matrix of the log root prior over the root window, normalised over
  it).

## Value

A draw by day matrix of prior probabilities.
