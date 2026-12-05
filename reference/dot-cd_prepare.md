# Prepare predictions for a set of posterior draws

Picks the draws, so their chain and iteration are known, and passes them
to
[`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html).
With a root curve, rows for the days of its window are added after those
of `newdata`.

## Usage

``` r
.cd_prepare(fit, newdata, ndraws = NULL)
```

## Arguments

- fit:

  A `brmsfit`.

- newdata:

  Data to predict for.

- ndraws:

  Number of draws, or `NULL` for all of them.

## Value

A list with `prep`, a `brmsprep`, and `index`, from
[`.cd_draw_index()`](https://samabbott.co.uk/chronodist/reference/dot-cd_draw_index.md).
