# Check an `epidist_chronodist_model` object

Checks that the columns the likelihood reads, `y` and `n` are present,
that the columns the likelihood reads are whole numbers without missing
values, and that `n` is not negative.

## Usage

``` r
# S3 method for class 'epidist_chronodist_model'
assert_epidist(data, ...)
```

## Arguments

- data:

  Object to validate

- ...:

  Not used.

## Value

`NULL`, invisibly, or an error.

## See also

Other chronodist_model:
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md),
[`chronodist-model`](https://chronodist.epinowcast.org/reference/chronodist-model.md),
[`epidist_family_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_family_model.epidist_chronodist_model.md),
[`epidist_fit_args.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_fit_args.epidist_chronodist_model.md),
[`epidist_formula_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_formula_model.epidist_chronodist_model.md),
[`epidist_model_prior.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_model_prior.epidist_chronodist_model.md),
[`epidist_newdata.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_newdata.epidist_chronodist_model.md),
[`epidist_stancode.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_stancode.epidist_chronodist_model.md),
[`epidist_transform_data_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_transform_data_model.epidist_chronodist_model.md),
[`is_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/is_epidist_chronodist_model.md),
[`new_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/new_epidist_chronodist_model.md)
