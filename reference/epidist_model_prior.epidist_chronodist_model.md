# Default priors for the `chronodist` model

The priors of every delay's parameters, the error and missingness
probabilities and their offsets, the error family, and `pgrowth` and the
root curve where the model has them. They are listed in
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md).
Change them with the `prior` argument of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

## Usage

``` r
# S3 method for class 'epidist_chronodist_model'
epidist_model_prior(data, formula, ...)
```

## Arguments

- data:

  An object with class corresponding to an implemented model.

- formula:

  The model's formula, from
  [`epidist::epidist_formula()`](https://epidist.epinowcast.org/reference/epidist_formula.html).

- ...:

  Not used.

## Value

A `brmsprior` object.

## See also

Other chronodist_model:
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md),
[`assert_epidist.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/assert_epidist.epidist_chronodist_model.md),
[`chronodist-model`](https://chronodist.epinowcast.org/reference/chronodist-model.md),
[`epidist_family_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_family_model.epidist_chronodist_model.md),
[`epidist_fit_args.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_fit_args.epidist_chronodist_model.md),
[`epidist_formula_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_formula_model.epidist_chronodist_model.md),
[`epidist_newdata.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_newdata.epidist_chronodist_model.md),
[`epidist_stancode.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_stancode.epidist_chronodist_model.md),
[`epidist_transform_data_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_transform_data_model.epidist_chronodist_model.md),
[`is_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/is_epidist_chronodist_model.md),
[`new_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/new_epidist_chronodist_model.md)
