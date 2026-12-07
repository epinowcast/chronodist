# Probability of a wrong date given the true date

A mixture of the error families of
[`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md),
with weights `pars$errortheta`. A uniform wrong date has probability
`1 / win`. A kernel is
[`.cd_kernel()`](https://samabbott.co.uk/chronodist/reference/dot-cd_kernel.md)
with shifts of up to `pars$error_reach` days, capped at `win - 1`.

## Usage

``` r
.cd_wrong(y, u, tref, win, pars)
```

## Arguments

- y:

  The recorded date.

- u:

  True dates.

- pars:

  A list with `pmf` (a list of draw by day matrices, one per delay),
  `perror` and `pmiss` (each a vector of draws, or a draw by event
  matrix when they differ by event), `pgrowth` (`NULL` without a growth
  prior) and `lroot` (`NULL` without a root curve; otherwise a draw by
  day matrix of the log root prior over the root window, normalised over
  it).

## Value

A draw by true date matrix.
