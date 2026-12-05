# A corrected line list

Turns
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
output into a line list with one row per individual, in the style of
`chronofix_linelist()`. Recorded dates are kept unless they are highly
likely errors, in which case the most likely true date replaces them.
Missing dates are imputed with the most likely true date when the event
has probably happened.

## Usage

``` r
chronodist_linelist(dates)
```

## Arguments

- dates:

  Output of
  [`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md).

## Value

A data frame with one row per individual and, for each event, the
corrected date and its status.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`summarise_draws_by()`](https://samabbott.co.uk/chronodist/reference/summarise_draws_by.md)
