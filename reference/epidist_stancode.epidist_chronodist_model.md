# The `chronodist` likelihood as Stan code for `brms`

The Stan functions of the likelihood and the data it needs, as `brms`
stan variables.

## Usage

``` r
# S3 method for class 'epidist_chronodist_model'
epidist_stancode(data, family, formula, ...)
```

## Arguments

- data:

  An object with class corresponding to an implemented model.

- family:

  The model's family, from
  [`epidist::epidist_family()`](https://epidist.epinowcast.org/reference/epidist_family.html).

- formula:

  The model's formula, from
  [`epidist::epidist_formula()`](https://epidist.epinowcast.org/reference/epidist_formula.html).

- ...:

  Not used.

## Value

A `stanvars` object.

## See also

Other chronodist_model:
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md),
[`assert_epidist.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/assert_epidist.epidist_chronodist_model.md),
[`chronodist-model`](https://samabbott.co.uk/chronodist/reference/chronodist-model.md),
[`epidist_family_model.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_family_model.epidist_chronodist_model.md),
[`epidist_formula_model.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_formula_model.epidist_chronodist_model.md),
[`epidist_model_prior.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_model_prior.epidist_chronodist_model.md),
[`epidist_newdata.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_newdata.epidist_chronodist_model.md),
[`epidist_transform_data_model.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_transform_data_model.epidist_chronodist_model.md),
[`is_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/is_epidist_chronodist_model.md),
[`new_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/new_epidist_chronodist_model.md)
