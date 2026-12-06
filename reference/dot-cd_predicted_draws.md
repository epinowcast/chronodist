# Long posterior predictive draws of the recorded dates from a `brmsprep`

Long posterior predictive draws of the recorded dates from a `brmsprep`

## Usage

``` r
.cd_predicted_draws(prep, data, index, strata = NULL)
```

## Arguments

- prep:

  A `brmsprep` object.

- data:

  The rows of `prep`, with a count `n` for each.

- index:

  Output of
  [`.cd_draw_index()`](https://samabbott.co.uk/chronodist/reference/dot-cd_draw_index.md)
  for the draws in `prep`.

- strata:

  `NULL` or a data frame with the strata columns of each row of `prep`,
  put first.

## Value

A data frame as returned by
[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md).
