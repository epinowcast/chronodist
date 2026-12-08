# Mean error probability of each chain and event

Uses the probabilities of the prepared draws, so covariates, random
effects and fixed values in the `perror` formulas are handled as in the
likelihood. Rows are averaged first, using at most `max_rows` of them
spread over `newdata`, and draws second.

## Usage

``` r
.cd_wrong_mode(prep, index, max_rows = 100L)
```

## Arguments

- prep:

  A `brmsprep` object.

- index:

  Draw index from
  [`.cd_prepare_draws()`](https://chronodist.epinowcast.org/reference/dot-cd_prepare_draws.md).

- max_rows:

  Most rows of `prep` to evaluate.

## Value

A `tibble` with `.chain`, `event`, `perror` and `flagged`.
