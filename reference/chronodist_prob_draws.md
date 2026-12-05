# Posterior draws of the error and missingness probabilities

The draws are in the long format of `tidybayes`, with one row per draw
and row of `newdata` and one column per probability.

## Usage

``` r
chronodist_prob_draws(fit, newdata = NULL, ndraws = NULL)
```

## Arguments

- fit:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- newdata:

  Rows to evaluate the parameters at. Defaults to the first row of the
  fitted data, which is enough for an intercept-only model.

- ndraws:

  Number of posterior draws. `NULL` uses all of them.

## Value

A data frame with columns `.row`, `.chain`, `.iteration`, `.draw`,
`perror` and, for a real-time fit, `pmiss` or one `pmiss<event>` column
per event.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_root_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_root_draws.md),
[`summarise_draws_by()`](https://samabbott.co.uk/chronodist/reference/summarise_draws_by.md)
