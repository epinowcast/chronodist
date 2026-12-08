# The inputs of one row of a `brmsprep` for the `epidisttree` likelihood

The inputs of one row of a `brmsprep` for the `epidisttree` likelihood

## Usage

``` r
.edt_prep_row(i, prep, cache = .edt_cache_of(prep))
```

## Arguments

- i:

  Row of the fitted data.

- prep:

  A `brmsprep` object.

- cache:

  An environment of delay pmfs, as in
  [`.edt_row_pars()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_pars.md).

## Value

A list with the recorded `dates` (relative to the anchor, `NA` where
unrecorded), `g`, `tobs`, `tref`, `win`, the count `n`, the `entry`
event index (`0` for the root), the parameters `pars` as used by
[`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md)
and the model `info`.
