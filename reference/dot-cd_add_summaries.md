# Add delay summaries with `epidist`

Uses
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).

## Usage

``` r
.cd_add_summaries(draws, family, probs = NULL)
```

## Arguments

- draws:

  Draws of one delay with its parameters as columns.

- family:

  The delay's family.

- probs:

  Optional quantiles.

## Value

`draws` with `mean`, `sd` and any quantile columns, as a data frame.
