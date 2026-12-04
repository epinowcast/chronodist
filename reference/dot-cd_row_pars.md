# The `chronodist` parameters of one row

The `chronodist` parameters of one row

## Usage

``` r
.cd_row_pars(prep, i, info, cache = new.env())
```

## Arguments

- prep:

  A `brmsprep` object.

- i:

  Row of the fitted data.

- info:

  The model attributes, as stored in the family.

- cache:

  An environment of delay pmfs, keyed by their parameters.

## Value

A list with `pmf`, `perror`, `pmiss` and `pgrowth` as used by
[`.cd_upward()`](https://samabbott.co.uk/chronodist/reference/dot-cd_upward.md).
`pmiss` is a draw by event matrix with `pmiss_by_event = TRUE`.
