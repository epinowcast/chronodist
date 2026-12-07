# The `chronodist` parameters of one row

The `chronodist` parameters of one row

## Usage

``` r
.cd_row_pars(prep, i, cache = new.env())
```

## Arguments

- prep:

  A `brmsprep` object.

- i:

  Row of the fitted data.

- cache:

  An environment of delay pmfs, keyed by their parameters. Pass one per
  call, so rows with the same parameters share their pmfs.

## Value

A list with `pmf`, `perror`, `pmiss` and `pgrowth` as used by
[`.cd_upward()`](https://samabbott.co.uk/chronodist/reference/dot-cd_upward.md).
`perror` and `pmiss` are draw by event matrices when an offset is not
fixed at `0` (see
[`.cd_event_prob()`](https://samabbott.co.uk/chronodist/reference/dot-cd_event_prob.md)),
and vectors of draws otherwise.
