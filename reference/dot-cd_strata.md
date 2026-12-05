# Rows and pathways of each stratum

Rows are sorted by stratum, so the rows of a stratum that hold
individuals are a block. The root window rows, which hold none, are left
out.

## Usage

``` r
.cd_strata(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

## Value

A list with `range`, a matrix of each stratum's first and last row (`1`
and `0` for a stratum with no such rows), and `paths`, a strata by
pathways matrix with `1` for each pathway with a row in the stratum.
