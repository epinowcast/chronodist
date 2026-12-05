# Prepare a multi-event line list for the `chronodist` model

Converts a line list with one row per individual and one date column per
event into an `epidist_chronodist_model` object for
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

## Usage

``` r
as_epidist_chronodist_model(
  data,
  delays,
  type = c("real_time", "retrospective"),
  pathway = NULL,
  obs_time = NULL,
  date_min = NULL,
  max_delay = 30,
  pmiss_by_event = FALSE,
  entry = NULL,
  primary = c("uniform", "expgrowth"),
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

- type:

  The observation model. `"real_time"` (the default) for a line list
  extracted during an outbreak, in which unrecorded events may not have
  happened yet. `"retrospective"` for a line list in which every event
  has happened, so unrecorded dates are missing at random. See Details.

- pathway:

  Optional name of a column giving each individual's pathway. Its values
  must match the pathways in `delays`. The pathway is assumed known. In
  real time this means a pathway must not encode an outcome that has not
  happened yet. The column is kept, so it can also be used in formulas.

- obs_time:

  The date the line list was extracted. Defaults to the latest recorded
  date. In real time it truncates every event.

- date_min:

  The earliest date an erroneous date can take. Defaults to the earliest
  recorded date. Erroneous dates are uniform over `date_min` to
  `obs_time`.

- max_delay:

  Maximum length of every delay in days. Delays are truncated to `0` to
  `max_delay - 1` days.

- pmiss_by_event:

  Logical. Whether each event has its own missingness probability rather
  than one shared by every event. Real time only.

- entry:

  Optional name of the event that puts an individual in the line list.
  It must be in every pathway. `NULL` (the default) or the root event
  means the line list is defined by the root event. Real time only.

- primary:

  The distribution of each primary event within its day, and the prior
  on the date of an unrecorded root event. `"uniform"` (the default) or
  `"expgrowth"`, which adds the growth rate `pgrowth` as a
  distributional parameter.

- id:

  Optional name of an identifier column, carried through.

## Value

A data frame of class `epidist_chronodist_model`. Its `type` attribute
holds the model type.

## Details

Dates are stored relative to each individual's earliest recorded date,
and the observation time relative to the same anchor. Individuals with
no recorded date are dropped, as they cannot appear in a line list.

`type` chooses the observation model, in the way the choice of
`as_epidist_*_model()` function chooses the model in `epidist`.

With `type = "real_time"` (the default) an event with no recorded date
is either missing, with probability `pmiss`, or has not happened yet by
`obs_time`. Recorded dates, correct or not, must be on or before
`obs_time`. This corrects the right truncation of every delay. Use it
for a line list extracted during an outbreak. The line list is assumed
to include individuals whose root event (for example onset) has
happened. A line list defined by a later event, such as a hospital line
list entered at admission, is also truncated on that event. Give it as
`entry` and each individual's likelihood is divided by the probability
that their entry event happened by `obs_time`. That probability averages
over a root event prior spanning `date_min` to `obs_time` (flat, or
growing with `primary = "expgrowth"`), so set `date_min` to the start of
the outbreak or of reporting. As individuals with no recorded date are
dropped, each real-time likelihood is also conditioned on at least one
recorded date. It is divided by the probability, under the same root
prior, that the entry event happened by `obs_time` and at least one date
is recorded.

With `type = "retrospective"` every event in an individual's pathway is
assumed to have happened, and every unrecorded date is treated as
missing at random, as in `chronofix`. There is no `pmiss`, and
`obs_time` only bounds the dates an erroneous date can take. Use it for
a line list extracted after every event has had time to happen. `entry`
and `pmiss_by_event` are real time only.

By default one `pmiss` applies to every event. With
`pmiss_by_event = TRUE` each event gets its own missingness probability,
named `pmiss` followed by the lower case letters of the event name (for
example `pmissonset` and `pmissdeath`). Each takes its own formula, such
as `pmissdeath ~ site`.

Each model type has default priors for its extra parameters, set by
[`epidist::epidist_model_prior()`](https://epidist.epinowcast.org/reference/epidist_model_prior.html).
The error probability `perror` has a `normal(-3, 1.5)` prior on its
logit intercept in both types. In real time each missingness probability
has a `normal(-2, 1.5)` prior on its logit intercept. With
`primary = "expgrowth"` the growth rate `pgrowth` has a `normal(0, 0.1)`
prior on its intercept. Change any of them with the `prior` argument of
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
# Real time: unrecorded events may not have happened by obs_time
as_epidist_chronodist_model(ll, delays, obs_time = as.Date("2025-01-10"))
#>      .anchor cd_pathway cd_tobs cd_tref cd_win   cd_d1 cd_d2   cd_d3 cd_stratum
#> 1 2025-01-01          1       9       0     10       0     3 -100000          1
#> 2 2025-01-05          1       5       0     10 -100000     1       0          1
#>   y n
#> 1 2 1
#> 2 2 1
# Retrospective: every event has happened
as_epidist_chronodist_model(ll, delays, type = "retrospective")
#>      .anchor cd_pathway cd_tobs cd_tref cd_win   cd_d1 cd_d2   cd_d3 cd_stratum
#> 1 2025-01-01          1      63       0      1       0     3 -100000          1
#> 2 2025-01-05          1      61       0      1 -100000     1       0          1
#>   y n
#> 1 2 1
#> 2 2 1
```
