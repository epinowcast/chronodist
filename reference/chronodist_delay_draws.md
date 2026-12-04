# Posterior draws of each delay's mean and standard deviation

Evaluates every delay's distributional parameters for the rows of
`newdata` and converts them to the mean and standard deviation of the
(untruncated) delay distribution.

## Usage

``` r
chronodist_delay_draws(fit, newdata = NULL, ndraws = NULL)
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

A data frame with columns `.draw`, `.row`, `delay`, `from`, `to`,
`pathway`, `family`, `mean` and `sd`.

## See also

Other postprocess:
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`summarise_draws_by()`](https://samabbott.co.uk/chronodist/reference/summarise_draws_by.md)
