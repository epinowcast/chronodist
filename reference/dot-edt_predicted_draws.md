# Long posterior predictive draws of the recorded dates from a `brmsprep`

Long posterior predictive draws of the recorded dates from a `brmsprep`

## Usage

``` r
.edt_predicted_draws(prep, data, index, strata = NULL)
```

## Arguments

- prep:

  A `brmsprep` object.

- data:

  The rows of `prep`, with a count `n` for each.

- index:

  The `index` of
  [`.edt_prepare()`](https://epidisttree.epinowcast.org/reference/dot-edt_prepare.md)
  for the draws in `prep`.

- strata:

  `NULL` or a data frame with the strata columns of each row of `prep`,
  put first.

## Value

A data frame as returned by
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md).
