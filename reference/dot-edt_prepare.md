# Prepare predictions for a set of posterior draws

Passes the draws to
[`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html)
and numbers them with
[`epidist::epidist_draw_index()`](https://epidist.epinowcast.org/reference/epidist_draw_index.html).
With a subset of draws, `.chain` and `.iteration` are `NA`, as in
`tidybayes`. With a root curve, rows for the days of its window are
added after those of `newdata`.

## Usage

``` r
.edt_prepare(object, newdata, ndraws = NULL, draw_ids = NULL, ...)
```

## Arguments

- object:

  A `brmsfit`.

- newdata:

  Data to predict for.

- ndraws:

  Number of draws, or `NULL` for all of them.

- draw_ids:

  Ids of the draws to use, or `NULL`.

- ...:

  Other arguments for
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html).

## Value

A list with `prep`, a `brmsprep`, and `index`, a data frame with columns
`.chain`, `.iteration` and `.draw`.
