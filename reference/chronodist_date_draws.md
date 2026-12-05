# Posterior draws of the true dates of each individual

For each posterior draw, samples each individual's true event dates and
whether each recorded date is wrong, given the delays, error and
missingness probabilities of that draw. The draws are in the long format
of `tidybayes`.
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
summarises the same samples.

## Usage

``` r
chronodist_date_draws(fit, data, ndraws = 100)
```

## Arguments

- fit:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- data:

  The `epidist_chronodist_model` the model was fitted to, with one row
  per individual. `fit$data` is aggregated to unique patterns, so pass
  the data from
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
  instead.

- ndraws:

  Number of posterior draws to use.

## Value

A data frame with one row per individual, event in their group and draw.
Columns are `.row`, `id`, `pathway`, `event`, `.chain`, `.iteration`,
`.draw`, the `recorded` date, the sampled true `date` and `error`,
whether the recorded date is wrong in that draw (`NA` if it is
unrecorded). In a real-time fit a true date after the observation time
means the event has not happened yet.

## See also

Other postprocess:
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_root_draws.md),
[`summarise_draws_by()`](https://samabbott.co.uk/chronodist/reference/summarise_draws_by.md)
