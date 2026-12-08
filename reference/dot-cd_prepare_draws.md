# Prepare draws for `newdata` without checking them

Prepare draws for `newdata` without checking them

## Usage

``` r
.cd_prepare_draws(object, newdata, ndraws = NULL, draw_ids = NULL, ...)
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

As
[`.cd_prepare()`](https://chronodist.epinowcast.org/reference/dot-cd_prepare.md).
