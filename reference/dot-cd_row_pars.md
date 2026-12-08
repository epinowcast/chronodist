# The `chronodist` parameters of one row

The `chronodist` parameters of one row

## Usage

``` r
.cd_row_pars(prep, i, cache = .cd_cache_of(prep))
```

## Arguments

- prep:

  A `brmsprep` object.

- i:

  Row of the fitted data.

- cache:

  An environment of delay pmfs, from
  [`.cd_cache_of()`](https://chronodist.epinowcast.org/reference/dot-cd_cache_of.md).

## Value

A list with `pmf`, `perror`, `pmiss` and `pgrowth` as used by
[`.cd_upward()`](https://chronodist.epinowcast.org/reference/dot-cd_upward.md).
`perror` and `pmiss` are draw by event matrices when an offset is not
fixed at `0` (see
[`.cd_event_prob()`](https://chronodist.epinowcast.org/reference/dot-cd_event_prob.md)),
and vectors of draws otherwise.
