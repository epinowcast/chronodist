# Log probability of each pathway for a row of a fit

The softmax of `0` and the `ppath` parameters, by draw.

## Usage

``` r
.edt_row_lpp(prep, i)
```

## Arguments

- prep:

  A `brmsprep` object.

- i:

  Row of the fitted data.

## Value

A draw by pathway matrix, or `NULL` when the pathway probabilities are
not in the model.
