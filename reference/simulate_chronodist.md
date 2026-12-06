# Simulate a multi-event line list with errors, missingness and truncation

Simulates true event dates on the delay trees of `delays`, then records
them as `chronofix` does. Each daily delay is drawn with
[`primarycensored::rpcens()`](https://primarycensored.epinowcast.org/reference/rprimarycensored.html)
as the likelihood assumes: the earlier event is uniform within its day,
or follows
[`primarycensored::rexpgrowth()`](https://primarycensored.epinowcast.org/reference/expgrowth.html)
at rate `growth`, and the delay is truncated at `max_delay`. Each date
that has happened by `obs_time` is missing with probability
`prop_missing` and otherwise wrong with probability `prob_error`, in
which case it is replaced by a uniformly drawn date between `date_min`
and `obs_time`. As in the model, the drawn date may be the true date.
Events after `obs_time` have not happened yet and are not recorded.
Individuals whose root event is after `obs_time`, or who have no
recorded date, are not in the line list. With an `entry` event, only
individuals whose entry event is on or before `obs_time` are in the line
list.

## Usage

``` r
simulate_chronodist(
  n,
  delays,
  mean,
  sd,
  family = brms::lognormal(),
  start,
  end,
  growth = 0,
  pathway_probs = NULL,
  prop_missing = 0.2,
  prob_error = 0.05,
  obs_time = NULL,
  date_min = start,
  entry = NULL,
  max_delay = 30
)
```

## Arguments

- n:

  Number of individuals before truncation.

- delays:

  A
  [`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md)
  object.

- mean, sd:

  Mean and standard deviation of each delay.

- family:

  The family of every delay, as in
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html),
  or the output of
  [`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md)
  to give some delays their own.

- start, end:

  First and last possible dates of the root event.

- growth:

  Daily exponential growth rate of root events. It is also the growth
  rate of each delay's primary event within its day, as with
  `primary = "expgrowth"` in
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).

- pathway_probs:

  Probabilities of each pathway in `delays`. Defaults to equal.

- prop_missing, prob_error:

  Probability a date is missing, and that a recorded date is wrong.
  `prop_missing` may also give one probability per event, named by event
  or in the event order of `delays`.

- obs_time:

  The date the line list is extracted. Defaults to the latest true date,
  so every event has happened.

- date_min:

  Earliest date an erroneous date can take. Defaults to `start`.

- entry:

  Optional name of the event that puts an individual in the line list,
  such as hospital admission. It must be in every pathway. `NULL` uses
  the root event.

- max_delay:

  Maximum length of every delay in days. Delays are truncated to `0` to
  `max_delay - 1` days, as in
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).
  `Inf` leaves them untruncated.

## Value

A list of data frames `observed`, `true` and `error`, one row per
individual in the line list, with columns `id`, `pathway` and one per
event.

## Examples

``` r
delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_chronodist(
  50, delays,
  mean = c(3, 5), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
  obs_time = as.Date("2025-02-20")
)
head(sim$observed)
#>   id pathway      onset     report       hosp
#> 1  1     all 2025-02-12       <NA>       <NA>
#> 2  2     all 2025-01-25 2025-01-28 2025-02-01
#> 3  3     all 2025-02-18 2025-02-20       <NA>
#> 4  4     all 2025-01-19 2025-01-22 2025-01-21
#> 5  5     all       <NA>       <NA> 2025-01-07
#> 6  6     all 2025-01-31 2025-02-02 2025-02-01
```
