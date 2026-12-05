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
  max_delay = 30,
  pmiss_by_event = FALSE,
  entry = NULL,
  primary = c("uniform", "expgrowth", "curve"),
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
  must match the pathways in `delays`. The pathway is assumed known. In
  real time this means a pathway must not encode an outcome that has not
  happened yet. The column is kept, so it can also be used in formulas.

- obs_time:

  The date the line list was extracted, or the name of a column of
  per-row extraction dates. It truncates every event and adds `pmiss`.
  `NULL` (the default) for no truncation, with unrecorded dates missing
  at random. See Details.

- date_min:

  The earliest date an erroneous date can take, and the first day of the
  root window (see Details). Defaults to the earliest recorded date less
  the tree's depth times `max_delay`, the furthest a root can fall
  before a recorded date. This widens the range of wrong dates beyond
  the recorded dates. Erroneous dates are uniform over `date_min` to the
  latest `obs_time`, or to the latest recorded date when `obs_time` is
  `NULL`.

- max_delay:

  Maximum length of every delay in days. Delays are truncated to `0` to
  `max_delay - 1` days.

- pmiss_by_event:

  Logical. Whether each event has its own missingness probability rather
  than one shared by every event. Needs `obs_time`.

- entry:

  Optional name of the event that puts an individual in the line list.
  It must be in every pathway. `NULL` (the default) or the root event
  means the line list is defined by the root event. Needs `obs_time`.

- primary:

  The distribution of each primary event within its day, and the prior
  on the date of the root event. `"uniform"` (the default) is uniform
  within the day with a flat prior on the root's date. `"expgrowth"`
  adds the growth rate `pgrowth` as a distributional parameter for both.
  `"curve"` is uniform within the day, with a root curve over calendar
  time as the prior on the root's date. A data frame of `date` and
  `incidence` gives a fixed root curve. See Details.

- id:

  Optional name of an identifier column, carried through.

## Value

A data frame of class `epidist_chronodist_model`.

## Details

Dates are stored relative to each individual's earliest recorded date,
and the observation time relative to the same anchor. Individuals with
no recorded date are dropped, as they cannot appear in a line list.

Whether `obs_time` is given sets the observation model.

With `obs_time`:

- An unrecorded event is missing, with probability `pmiss`, or has not
  happened by `obs_time`.

- Recorded dates must be on or before `obs_time`.

- This corrects the right truncation of every delay.

- Truncation has no effect on individuals long before `obs_time`.

- Each likelihood is conditioned on at least one recorded date.

- With `entry`, each likelihood is also conditioned on the entry event
  having happened by `obs_time`. Use it for a line list defined by a
  later event, such as hospital admission.

- These conditions average over a root event prior from `date_min` to
  `obs_time`.

With `obs_time = NULL` (the default):

- Every event is assumed to have happened.

- Unrecorded dates are missing at random, as in `chronofix`.

- There is no truncation and no `pmiss`.

- Erroneous dates fall up to the latest recorded date.

- `entry` and `pmiss_by_event` are not available.

By default one `pmiss` applies to every event. With
`pmiss_by_event = TRUE` each event gets its own missingness probability,
named `pmiss` followed by the lower case letters of the event name (for
example `pmissonset` and `pmissdeath`). Each takes its own formula, such
as `pmissdeath ~ site`.

The root event falls in the *root window*, from `date_min` to the latest
`obs_time`, whenever the fit has one: in real time, with
`primary = "expgrowth"` or with a root curve. Roots cannot fall before
`date_min`.

With `primary = "curve"` the root's date follows a curve over the root
window. The log of the curve is the distributional parameter `lroot`, a
smooth in `root_day`, the day of the window counted from zero. Its
default formula is `lroot ~ s(root_day)`. It takes any `brms` smooth in
`root_day` alone, such as `lroot ~ s(root_day, k = 20)`. The curve is
normalised over the window, so only its shape is estimated and no case
counts are needed. A curve estimated elsewhere, for example by
`epinowcast` or `EpiNow2`, can be given instead as a data frame with
columns `date` and `incidence` covering every day of the window. It is
then fixed. A smooth curve adds one row per day of the window, with no
individuals, to the data `brms` sees. They add nothing to the likelihood
but are counted by `loo()` and shown by `pp_check()`.

Default priors for the extra parameters are set by
[`epidist::epidist_model_prior()`](https://epidist.epinowcast.org/reference/epidist_model_prior.html),
with and without `obs_time`. The error probability `perror` has a
`normal(-3, 1.5)` prior on its logit intercept. With `obs_time` each
missingness probability has a `normal(-2, 1.5)` prior on its logit
intercept. With `primary = "expgrowth"` the growth rate `pgrowth` has a
`normal(0, 0.1)` prior on its intercept. Change any of them with the
`prior` argument of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

## See also

Other data:
[`is_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/is_epidist_chronodist_model.md)

## Examples

``` r
delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
ll <- data.frame(
  onset = as.Date(c("2025-01-01", NA)),
  report = as.Date(c("2025-01-04", "2025-01-06")),
  hosp = as.Date(c(NA, "2025-01-05"))
)
# With obs_time: unrecorded events may not have happened by then
as_epidist_chronodist_model(ll, delays, obs_time = as.Date("2025-01-10"))
#>      .anchor  .obs_time cd_pathway cd_tobs cd_tref cd_win   cd_d1 cd_d2   cd_d3
#> 1 2025-01-01 2025-01-10          1       9     -30     40       0     3 -100000
#> 2 2025-01-05 2025-01-10          1       5     -30     40 -100000     1       0
#>   cd_stratum y n
#> 1          1 2 1
#> 2          1 2 1
# Without: every event has happened and unrecorded dates are missing
as_epidist_chronodist_model(ll, delays)
#>      .anchor  .obs_time cd_pathway cd_tobs cd_tref cd_win   cd_d1 cd_d2   cd_d3
#> 1 2025-01-01 2025-01-06          1      63     -30      1       0     3 -100000
#> 2 2025-01-05 2025-01-06          1      61     -30      1 -100000     1       0
#>   cd_stratum y n
#> 1          1 2 1
#> 2          1 2 1
```
