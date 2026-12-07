# Define the model-specific component of the `chronodist` custom formula

Adds the variables the likelihood reads from the data, and fixes the
distributional parameters the formula leaves out, such as offsets it
does not name.

## Usage

``` r
# S3 method for class 'epidist_chronodist_model'
epidist_formula_model(data, formula, ...)
```

## Arguments

- data:

  An object with class corresponding to an implemented model.

- formula:

  An object of class
  [stats::formula](https://rdrr.io/r/stats/formula.html) or
  [brms::brmsformula](https://paulbuerkner.com/brms/reference/brmsformula.html)
  (or one that can be coerced to those classes). A symbolic description
  of the model to be fitted. A formula must be provided for the
  distributional parameter `mu`, and may optionally be provided for
  other distributional parameters.

- ...:

  Not used.

## Value

A `brmsformula` object.

## See also

Other chronodist_model:
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md),
[`assert_epidist.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/assert_epidist.epidist_chronodist_model.md),
[`chronodist-model`](https://samabbott.co.uk/chronodist/reference/chronodist-model.md),
[`epidist_family_model.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_family_model.epidist_chronodist_model.md),
[`epidist_model_prior.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_model_prior.epidist_chronodist_model.md),
[`epidist_newdata.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_newdata.epidist_chronodist_model.md),
[`epidist_stancode.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_stancode.epidist_chronodist_model.md),
[`epidist_transform_data_model.epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/epidist_transform_data_model.epidist_chronodist_model.md),
[`is_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/is_epidist_chronodist_model.md),
[`new_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/new_epidist_chronodist_model.md)
