# Long draws of the error and missingness probabilities from a `brmsprep`

Long draws of the error and missingness probabilities from a `brmsprep`

## Usage

``` r
.cd_prob_draws(prep, data, index, rows, strata = NULL)
```

## Arguments

- prep:

  A `brmsprep` object.

- data:

  The `epidist_chronodist_model` behind it.

- index:

  Output of
  [`.cd_draw_index()`](https://samabbott.co.uk/chronodist/reference/dot-cd_draw_index.md)
  for the draws in `prep`.

- rows:

  Rows of `prep` to use.

- strata:

  `NULL` or a data frame with the strata columns of each row of `prep`,
  put first.

## Value

A data frame as returned by
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md).
