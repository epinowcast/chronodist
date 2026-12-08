# Rows, pathways and delay pmfs of each stratum

Rows are sorted by stratum, so the rows of a stratum that hold
individuals are a block. The root window rows, which hold none, are left
out.

## Usage

``` r
.cd_strata(data)
```

## Arguments

- data:

  An `epidist_chronodist_model` after
  [`epidist::epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

## Value

A list with `range`, a matrix of each stratum's first and last row (`1`
and `0` for a stratum with no such rows) and its root curve (`cd_curve`,
`1` without one), `paths`, a strata by pathways matrix with `1` for each
pathway with a row in the stratum, and `pmf`, a strata by delays matrix
numbering the distinct pmfs of each delay. Strata with the same number
share that delay's pmf.
