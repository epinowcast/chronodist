# Probability draws in long format for plotting

A probability that is the same for every event in every draw is shown
once. Otherwise it is shown for each event.

## Usage

``` r
.cd_prob_long(draws, cols)
```

## Arguments

- draws:

  Output of
  [`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md).

- cols:

  The probability columns to show.

## Value

A data frame with `.row`, `.variable` and `.value`. `.variable` is a
factor in the order shown.
