# Probability draws in long format for plotting

A probability that is the same for every event in every draw is shown
once. Otherwise it is shown for each event.

## Usage

``` r
.edt_prob_long(draws, cols)
```

## Arguments

- draws:

  Output of
  [`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md).

- cols:

  The probability columns to show.

## Value

A data frame with `.row`, `.variable` and `.value`. `.variable` is a
factor in the order shown.
