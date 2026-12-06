# Sum the rows of a data set that share every model column

Sum the rows of a data set that share every model column

## Usage

``` r
.cd_aggregate(data, by_cols)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

- by_cols:

  The columns rows must share.

## Value

A data frame with `by_cols` and `n`, the number of individuals.
