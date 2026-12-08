# The `epidisttree` parameters of one row

The `epidisttree` parameters of one row

## Usage

``` r
.edt_row_pars(prep, i, cache = .edt_cache_of(prep))
```

## Arguments

- prep:

  A `brmsprep` object.

- i:

  Row of the fitted data.

- cache:

  An environment of delay pmfs, from
  [`.edt_cache_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_cache_of.md).

## Value

A list with `pmf`, `perror`, `pmiss` and `pgrowth` as used by
[`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md).
`perror` and `pmiss` are draw by event matrices when an offset is not
fixed at `0` (see
[`.edt_event_prob()`](https://epidisttree.epinowcast.org/reference/dot-edt_event_prob.md)),
and vectors of draws otherwise.
