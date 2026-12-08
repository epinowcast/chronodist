# Class constructor for `epidist_chronodist_model` objects

Sets the class only.
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md)
builds the columns and attributes the model needs, so use it to prepare
a line list. As in `epidist`, the `epidist_data` class follows the model
class and the classes `data` already has, such as `tbl_df`, are kept.

## Usage

``` r
new_epidist_chronodist_model(data)
```

## Arguments

- data:

  A data frame to convert.

## Value

An object of class `epidist_chronodist_model` and `epidist_data`.

## See also

Other chronodist_model:
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md),
[`assert_epidist.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/assert_epidist.epidist_chronodist_model.md),
[`chronodist-model`](https://chronodist.epinowcast.org/reference/chronodist-model.md),
[`epidist_family_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_family_model.epidist_chronodist_model.md),
[`epidist_fit_args.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_fit_args.epidist_chronodist_model.md),
[`epidist_formula_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_formula_model.epidist_chronodist_model.md),
[`epidist_model_prior.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_model_prior.epidist_chronodist_model.md),
[`epidist_newdata.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_newdata.epidist_chronodist_model.md),
[`epidist_stancode.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_stancode.epidist_chronodist_model.md),
[`epidist_transform_data_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_transform_data_model.epidist_chronodist_model.md),
[`is_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/is_epidist_chronodist_model.md)

## Examples

``` r
delays <- chronodist_delays("onset", "report")
ll <- data.frame(
  onset = as.Date(c("2025-01-01", "2025-01-03")),
  report = as.Date(c("2025-01-04", "2025-01-06"))
)
data <- as_epidist_chronodist_model(ll, delays)
#> Using `max_delay` of onsetreport = 7 days, set from the recorded delays. Give
#> `max_delay` to change them, and lower them to fit faster.
# Restore the class after an operation that drops it
new_epidist_chronodist_model(as.data.frame(data))
#>      .anchor  .obs_date cd_pathway cd_tobs cd_tref cd_win cd_ewin root_day
#> 1 2025-01-01 2025-01-06          1       5      -7     13      13        0
#> 2 2025-01-03 2025-01-06          1       3      -9     13      13        0
#>   cd_d1 cd_d2 cd_stratum cd_curve y n cd_paths
#> 1     0     3          1        1 2 1        1
#> 2     0     3          1        1 2 1        1
```
