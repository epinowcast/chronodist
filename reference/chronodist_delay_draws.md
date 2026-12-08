# Keep the `chronodist_delay_draws` class through `dplyr` verbs

Base subsetting, renaming and the `dplyr` verbs keep the
`chronodist_delay_draws` class, and with it the
[plot()](https://chronodist.epinowcast.org/reference/plot.chronodist_delay_draws.md)
method.

## Usage

``` r
# S3 method for class 'chronodist_delay_draws'
x[...]

# S3 method for class 'chronodist_delay_draws'
names(x) <- value

# S3 method for class 'chronodist_delay_draws'
dplyr_reconstruct(data, template)

# S3 method for class 'chronodist_delay_draws'
dplyr_row_slice(data, i, ...)

# S3 method for class 'chronodist_delay_draws'
dplyr_col_modify(data, cols)

# S3 method for class 'chronodist_delay_draws'
group_by(.data, ..., .add = FALSE, .drop = TRUE)

# S3 method for class 'chronodist_delay_draws'
ungroup(x, ...)
```

## Arguments

- x, .data, data:

  A `chronodist_delay_draws` object.

- template, i, cols, value, ..., .add, .drop:

  Passed to the underlying method.

## Value

The modified object with the `chronodist_delay_draws` class.

## See also

Other postprocess:
[`chronodist_check_fit()`](https://chronodist.epinowcast.org/reference/chronodist_check_fit.md),
[`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md),
[`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md),
[`chronodist_delay_summary_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_summary_draws.md),
[`chronodist_linelist()`](https://chronodist.epinowcast.org/reference/chronodist_linelist.md),
[`chronodist_pathway_draws()`](https://chronodist.epinowcast.org/reference/chronodist_pathway_draws.md),
[`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md),
[`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://chronodist.epinowcast.org/reference/chronodist_root_draws.md),
[`epidist_delay_family.chronodist_family()`](https://chronodist.epinowcast.org/reference/epidist_delay_family.chronodist_family.md)
