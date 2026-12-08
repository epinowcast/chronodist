# Build `newdata` for the `chronodist` model

The `chronodist` method of
[`epidist::epidist_newdata()`](https://epidist.epinowcast.org/reference/epidist_newdata.html).
It expands the variables given in `...` into a grid, as
[`tidyr::expand()`](https://tidyr.tidyverse.org/reference/expand.html)
does, and copies the model's own columns from the first row of `data`,
with a weight `n` of one. Pass the result as `newdata` to
[`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md).

## Usage

``` r
# S3 method for class 'epidist_chronodist_model'
epidist_newdata(data, ...)
```

## Arguments

- data:

  An `epidist_chronodist_model` from
  [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md).

- ...:

  Variables to expand into a grid, passed to
  [`tidyr::expand()`](https://tidyr.tidyverse.org/reference/expand.html).
  Supply the variables used in the model's formulas. Supply none for an
  intercept-only model.

## Value

A `tibble` of `newdata` ready to predict from.

## See also

Other chronodist_model:
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md),
[`assert_epidist.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/assert_epidist.epidist_chronodist_model.md),
[`chronodist-model`](https://chronodist.epinowcast.org/reference/chronodist-model.md),
[`epidist_family_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_family_model.epidist_chronodist_model.md),
[`epidist_fit_args.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_fit_args.epidist_chronodist_model.md),
[`epidist_formula_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_formula_model.epidist_chronodist_model.md),
[`epidist_model_prior.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_model_prior.epidist_chronodist_model.md),
[`epidist_stancode.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_stancode.epidist_chronodist_model.md),
[`epidist_transform_data_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_transform_data_model.epidist_chronodist_model.md),
[`is_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/is_epidist_chronodist_model.md),
[`new_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/new_epidist_chronodist_model.md)

## Examples

``` r
delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
ll <- data.frame(
  onset = as.Date(c("2025-01-01", NA)),
  report = as.Date(c("2025-01-04", "2025-01-06")),
  hosp = as.Date(c(NA, "2025-01-05")),
  site = c("a", "b")
)
data <- as_epidist_chronodist_model(ll, delays)
#> Using `max_delay` of onsetreport = 7, onsethosp = 7 days, set from the recorded
#> delays. Give `max_delay` to change them, and lower them to fit faster.
#> ℹ No pair of dates is recorded for "onsethosp", so it takes the largest of the
#>   others.
epidist::epidist_newdata(data)
#> # A tibble: 1 × 16
#>   .anchor    .obs_date  cd_pathway cd_tobs cd_tref cd_win cd_ewin cd_d1 cd_d2
#>   <date>     <date>          <int>   <int>   <int>  <int>   <int> <int> <int>
#> 1 2025-01-01 2025-01-06          1       5      -7     13      13     0     3
#> # ℹ 7 more variables: cd_d3 <int>, cd_stratum <int>, cd_curve <int>,
#> #   cd_paths <int>, root_day <int>, y <int>, n <dbl>
epidist::epidist_newdata(data, site)
#> # A tibble: 2 × 17
#>   site  .anchor    .obs_date  cd_pathway cd_tobs cd_tref cd_win cd_ewin cd_d1
#>   <chr> <date>     <date>          <int>   <int>   <int>  <int>   <int> <int>
#> 1 a     2025-01-01 2025-01-06          1       5      -7     13      13     0
#> 2 b     2025-01-01 2025-01-06          1       5      -7     13      13     0
#> # ℹ 8 more variables: cd_d2 <int>, cd_d3 <int>, cd_stratum <int>,
#> #   cd_curve <int>, cd_paths <int>, root_day <int>, y <int>, n <dbl>
```
