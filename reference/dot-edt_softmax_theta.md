# Mixing weights of an error mixture

A softmax with the first family as reference, whose linear predictor is
0, as in
[`brms::mixture()`](https://paulbuerkner.com/brms/reference/mixture.html).

## Usage

``` r
.edt_softmax_theta(eta)
```

## Arguments

- eta:

  A draw by family matrix of the linear predictors of every family but
  the first, or a vector for one family.

## Value

A draw by family matrix of weights that sum to one, the first family
first.
