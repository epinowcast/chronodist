# Chain, iteration and draw of a set of posterior draws

Follows `tidybayes`, where draws are numbered across chains.

## Usage

``` r
.cd_draw_index(draw_ids, nchains, niterations)
```

## Arguments

- draw_ids:

  Draw numbers.

- nchains:

  Number of chains.

- niterations:

  Number of post-warmup iterations per chain.

## Value

A data frame with columns `.chain`, `.iteration` and `.draw`. Chain and
iteration are `NA` when the draws do not fit the chains.
