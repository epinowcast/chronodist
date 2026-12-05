# Add delay summaries with `epidist`

Uses
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
It has no closed form for the exponential, so an exponential delay is
summarised as a gamma with shape one, which is the same distribution.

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
