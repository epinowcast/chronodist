# Check a fit for a chain that treats every date as wrong

The likelihood has a second mode in which every recorded date is wrong.
A chain that lands there has an error probability, `perror`, near 1, the
root curve collapses and the delays come out short. The default starting
values make this rare, but a user's own `init`, a wider prior or a
different data set can still reach it. R-hat does not catch it when
every chain shares the mode.

## Usage

``` r
chronodist_check_fit(object)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

## Value

A `tibble` with one row per chain and event, with columns `.chain`,
`event` (`"perror"` when every event shares one value, and otherwise the
event's key as in its `perror<event>` offset), `perror` (the chain's
mean probability) and `flagged`. It is returned invisibly. `.chain` is
`NA` when the draws are a subset.

## Details

The check evaluates the error probability of each event, from the shared
`perror` and the event's offset, at one row per stratum of the fit, with
the model's formulas. It averages the probability over the rows and then
over the draws of each chain. It warns, with class
`chronodist_wrong_mode`, when any chain averages above 0.9 for any
event, whether or not the other chains agree. The same warning comes
from
[`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md)
and the other functions that return draws for a fit. Muffle it with
[`suppressWarnings()`](https://rdrr.io/r/base/warning.html) using that
class.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md),
[`chronodist_delay_draws`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md),
[`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md),
[`chronodist_delay_summary_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_summary_draws.md),
[`chronodist_linelist()`](https://chronodist.epinowcast.org/reference/chronodist_linelist.md),
[`chronodist_pathway_draws()`](https://chronodist.epinowcast.org/reference/chronodist_pathway_draws.md),
[`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md),
[`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://chronodist.epinowcast.org/reference/chronodist_root_draws.md),
[`epidist_delay_family.chronodist_family()`](https://chronodist.epinowcast.org/reference/epidist_delay_family.chronodist_family.md)

## Examples

``` r
if (FALSE) { # \dontrun{
delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_chronodist(
  100, delays,
  mean = c(3, 5), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
data <- as_epidist_chronodist_model(sim$observed, delays)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal(),
  chains = 2, cores = 2, refresh = 0
)
chronodist_check_fit(fit)
} # }
```
