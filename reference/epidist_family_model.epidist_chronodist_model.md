# Create the model-specific component of the `chronodist` custom family

Sets each delay's family and the error family from
[`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md),
and builds the `brms` custom family with every distributional parameter
of the model (see
[chronodist-model](https://samabbott.co.uk/chronodist/reference/chronodist-model.md)).

## Usage

``` r
# S3 method for class 'epidist_chronodist_model'
epidist_family_model(data, family, ...)
```

## Arguments

- data:

  An object with class corresponding to an implemented model.

- family:

  Output of a call to
  [`brms::brmsfamily()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  with additional information as provided by `.add_dpar_info()`

- ...:

  Not used.

## Value

A `brms` custom family object.

## See also

Other chronodist_model:
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md),
[`assert_epidist.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/assert_epidist.epidist_chronodist_model.md),
[`chronodist-model`](https://samabbott.co.uk/chronodist/reference/chronodist-model.md),
[`epidist_formula_model.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_formula_model.epidist_chronodist_model.md),
[`epidist_model_prior.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_model_prior.epidist_chronodist_model.md),
[`epidist_newdata.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_newdata.epidist_chronodist_model.md),
[`epidist_stancode.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_stancode.epidist_chronodist_model.md),
[`epidist_transform_data_model.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_transform_data_model.epidist_chronodist_model.md),
[`is_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/is_epidist_chronodist_model.md),
[`new_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/new_epidist_chronodist_model.md)
