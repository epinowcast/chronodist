# The inputs of one row of a `brmsprep` for the `chronodist` likelihood

The inputs of one row of a `brmsprep` for the `chronodist` likelihood

## Usage

``` r
.cd_prep_row(i, prep)
```

## Arguments

- i:

  Row of the fitted data.

- prep:

  A `brmsprep` object.

## Value

A list with the recorded `dates` (relative to the anchor, `NA` where
unrecorded), `g`, `tobs`, `tref`, `win`, the count `n`, the `entry`
event index (`0` for the root), the parameters `pars` as used by
[`.cd_upward()`](https://samabbott.co.uk/chronodist/reference/dot-cd_upward.md)
and the model `info`.
