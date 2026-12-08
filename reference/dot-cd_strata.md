# Rows, pathways and delay pmfs of each stratum

Rows are sorted by stratum, so the rows of a stratum with components
(see
[`.cd_components()`](https://chronodist.epinowcast.org/reference/dot-cd_components.md))
are a block. The root window rows, which have none, are left out.

## Usage

``` r
.cd_strata(data, comp = .cd_components(data))
```

## Arguments

- data:

  An `epidist_chronodist_model` after
  [`epidist::epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- comp:

  Output of
  [`.cd_components()`](https://chronodist.epinowcast.org/reference/dot-cd_components.md).

## Value

A list with `range`, a matrix of each stratum's first and last row (`1`
and `0` for a stratum with no such rows) and its root curve (`cd_curve`,
`1` without one), `paths`, a strata by pathways matrix with `1` for each
pathway of a component in the stratum, and `pmf`, a strata by delays
matrix numbering the distinct pmfs of each delay. Strata with the same
number share that delay's pmf.
