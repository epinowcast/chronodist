# Posterior draws of the root curve

The prior on the date of the root event fitted with `primary = "curve"`
in
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).
It is the share of root events, usually onsets, on each day of the root
window, among individuals who would be in the line list without
truncation. The draws are in the long format of `tidybayes`.

## Usage

``` r
chronodist_root_draws(fit, ndraws = NULL)
```

## Arguments

- fit:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- ndraws:

  Number of posterior draws. `NULL` uses all of them.

## Value

A data frame with columns `.chain`, `.iteration`, `.draw`, `date` and
`prior`, the probability of the root falling on that date. Each draw's
`prior` sums to one over the root window.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`summarise_draws_by()`](https://samabbott.co.uk/chronodist/reference/summarise_draws_by.md)
