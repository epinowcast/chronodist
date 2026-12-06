# Prepare a multi-event line list for the `chronodist` model

Converts a line list with one row per individual and one date column per
event into an `epidist_chronodist_model` object for
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

## Usage

``` r
as_epidist_chronodist_model(
  data,
  delays,
  pathway = NULL,
  obs_time = NULL,
  date_min = NULL,
  max_delay = NULL,
  obs_time_threshold = 2,
  pmiss_by_event = TRUE,
  entry = NULL,
  primary = c("curve", "uniform", "expgrowth"),
  id = NULL
)
```

## Arguments

- data:

  A data frame with one row per individual.

- delays:

  A
  [`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md)
  object.

- pathway:

  Optional name of a column giving each individual's pathway. Its values
  must match the pathways in `delays`. The pathway is assumed known, so
  it must not encode an outcome that may not have happened by the
  observation time. The column is kept, so it can also be used in
  formulas.

- obs_time:

  The date the line list was extracted, or the name of a column of
  per-row extraction dates. `NULL` (the default) uses the latest
  recorded date. `Inf`, for all rows or for some rows of a column, is no
  right truncation. See Details.

- date_min:

  The earliest date an erroneous date can take, and the first day of the
  root window (see Details). Defaults to the earliest recorded date less
  the tree's depth times `max_delay`, the furthest a root can fall
  before a recorded date. This widens the range of wrong dates beyond
  the recorded dates. Erroneous dates are uniform over `date_min` to the
  row's observation time, or to the end of the root window when that is
  `Inf`.

- max_delay:

  Maximum length of every delay in days. Delays are truncated to `0` to
  `max_delay - 1` days. `NULL` (the default) sets it from the recorded
  delays (see Details).

- obs_time_threshold:

  Ratio of the default `max_delay` to the longest recorded delay, as in
  [`epidist::as_epidist_marginal_model()`](https://epidist.epinowcast.org/reference/as_epidist_marginal_model.html).
  Must be finite and at least 1. Default is 2. Not used when `max_delay`
  is given.

- pmiss_by_event:

  Logical. Whether each event has its own missingness probability (the
  default) rather than one shared by every event.

- entry:

  Optional name of the event that puts an individual in the line list.
  It must be in every pathway. `NULL` (the default) means an individual
  enters the line list at their first recorded date, which suits a line
  list that adds events as they are reported. The root event is the
  same, as any recorded date means the root has happened. Give a later
  event, such as `"hosp"`, for a line list defined by that event.

- primary:

  The distribution of each primary event within its day, and the prior
  on the date of the root event. `"curve"` (the default) is uniform
  within the day, with a smooth root curve over calendar time as the
  prior on the root's date. `"uniform"` is uniform within the day with a
  flat prior on the root's date, the prior of `chronofix`. `"expgrowth"`
  adds the growth rate `pgrowth` as a distributional parameter for both.
  A data frame of `date` and `incidence` gives a fixed root curve. See
  Details.

- id:

  Optional name of an identifier column, carried through.

## Value

A data frame of class `epidist_chronodist_model`.

## Details

Individuals with no recorded date are dropped, as they cannot appear in
a line list.

Every row has an observation time, as in
[`epidist::as_epidist_marginal_model()`](https://epidist.epinowcast.org/reference/as_epidist_marginal_model.html).
By default it is the latest recorded date.

- An unrecorded event is missing, with probability `pmiss`, or has not
  happened by the observation time.

- Recorded dates must be on or before the observation time.

- This corrects the right truncation of every delay.

- Each likelihood is conditioned on at least one recorded date.

- With `entry`, each likelihood is also conditioned on the entry event
  having happened by the observation time. Use it for a line list
  defined by a later event, such as hospital admission.

- Use `obs_time = Inf` to fit without truncation.

By default `max_delay` is `obs_time_threshold` times the longest
recorded delay, plus one day, as
[`epidist::as_epidist_marginal_model()`](https://epidist.epinowcast.org/reference/as_epidist_marginal_model.html)
treats observation times beyond that as having no truncation. The
longest recorded delay is the largest 95th percentile of the delays
between recorded dates, one per delay, so that a few wrong dates do not
set it. Delays longer than `max_delay - 1` days are read as wrong dates,
so raise `max_delay` if a delay may have a longer tail, and lower it to
fit faster.

Rows whose latest recorded date is at least the tree's depth times
`max_delay - 1` days before their observation time cannot be truncated
unless every recorded date is wrong. Their likelihood is computed on a
cheaper path that gives the same value.

By default each event has its own missingness probability, named `pmiss`
followed by the lower case letters of the event name (for example
`pmissonset` and `pmissdeath`). Each takes its own formula, such as
`pmissdeath ~ site`. Events are often missing at very different rates,
and a shared `pmiss` then reads the extra unrecorded dates of the most
often missing event as not yet happened, which lengthens the delays into
it. `pmiss_by_event = FALSE` uses one `pmiss` for every event. A pathway
with a single event cannot inform `pmiss`, so its prior alone sets it
there.

The root event falls in the *root window*, from `date_min` to the latest
finite observation time, or to the latest recorded date if that is
later.

By default (`primary = "curve"`) the root's date follows a curve over
the root window. The log of the curve is the distributional parameter
`lroot`, a smooth in `root_day`, the day of the window counted from
zero. Its default formula is `lroot ~ s(root_day, k = 3)`, with a
`normal(0, 1)` prior on the smooth's standard deviation (`sds`). This
lets the growth rate change over the window, but slowly, and keeps the
fit fast. For an outbreak that changes faster, raise `k` through the
`formula` of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html),
for example `brms::bf(mu ~ 1, lroot ~ s(root_day, k = 10))`, or loosen
the prior with
`brms::prior(normal(0, 2), class = "sds", dpar = "lroot")`. The `lroot`
formula takes any `brms` smooth in `root_day` alone. A window of one or
two days is too short for a curve, so the prior is then flat, as with
`primary = "uniform"`. The curve is normalised over the window, so only
its shape is estimated. A fixed curve, for example from `epinowcast` or
`EpiNow2`, can be given instead as a data frame with columns `date` and
`incidence` covering every day of the window. A smooth curve adds one
row per day of the window, with no individuals, to the data `brms` sees.
They add nothing to the likelihood but are counted by `loo()` and shown
by `pp_check()`.

The default priors are on the link scale of each parameter.

- Delay parameters take `epidist`'s family priors. Any it leaves out
  take `normal(1.5, 1)` for the location and `normal(0, 1)` otherwise.

- `perror`: `normal(-3, 1.5)`.

- `pmiss`, or each `pmiss<event>`: `normal(-2, 1.5)`.

- `pgrowth`: `normal(0, 0.25)`, as in `epidist`.

- The standard deviation of the root curve smooth: `normal(0, 1)`.

See them with
[`epidist::epidist_prior()`](https://epidist.epinowcast.org/reference/epidist_prior.html)
and change them with the `prior` argument of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

## See also

Other chronodist_model:
[`is_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/is_epidist_chronodist_model.md)

## Examples

``` r
delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
ll <- data.frame(
  onset = as.Date(c("2025-01-01", NA)),
  report = as.Date(c("2025-01-04", "2025-01-06")),
  hosp = as.Date(c(NA, "2025-01-05"))
)
# Observed up to the latest recorded date
as_epidist_chronodist_model(ll, delays)
#> Using a `max_delay` of 7 days, 2 times the longest recorded delay. Give
#> `max_delay` to change it, and lower it to fit faster.
#>      .anchor  .obs_time cd_pathway cd_tobs cd_tref cd_win root_day   cd_d1
#> 1 2025-01-01 2025-01-06          1       5      -7     13        0       0
#> 2 2025-01-05 2025-01-06          1       1     -11     13        0 -100000
#>   cd_d2   cd_d3 cd_stratum y n
#> 1     3 -100000          1 2 1
#> 2     1       0          1 2 1
# Observed up to a later date
as_epidist_chronodist_model(ll, delays, obs_time = as.Date("2025-01-10"))
#> Using a `max_delay` of 7 days, 2 times the longest recorded delay. Give
#> `max_delay` to change it, and lower it to fit faster.
#>      .anchor  .obs_time cd_pathway cd_tobs cd_tref cd_win root_day   cd_d1
#> 1 2025-01-01 2025-01-10          1       9      -7     17        0       0
#> 2 2025-01-05 2025-01-10          1       5     -11     17        0 -100000
#>   cd_d2   cd_d3 cd_stratum y n
#> 1     3 -100000          1 2 1
#> 2     1       0          1 2 1
# No right truncation
as_epidist_chronodist_model(ll, delays, obs_time = Inf)
#> Using a `max_delay` of 7 days, 2 times the longest recorded delay. Give
#> `max_delay` to change it, and lower it to fit faster.
#>      .anchor .obs_time cd_pathway    cd_tobs cd_tref cd_win root_day   cd_d1
#> 1 2025-01-01       Inf          1 1000000000      -7     13        0       0
#> 2 2025-01-05       Inf          1 1000000000     -11     13        0 -100000
#>   cd_d2   cd_d3 cd_stratum y n
#> 1     3 -100000          1 2 1
#> 2     1       0          1 2 1
```
