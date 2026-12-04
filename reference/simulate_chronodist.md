# Simulate a multi-event line list with errors, missingness and truncation

Simulates true event dates on the delay trees of `delays`, then records
them as `chronofix` does: each date that has happened by `obs_time` is
missing with probability `prop_missing` and otherwise wrong with
probability `prob_error`, in which case it is replaced by a uniformly
drawn date between `date_min` and `obs_time`. Events after `obs_time`
have not happened yet and are not recorded. Individuals whose root event
is after `obs_time`, or who have no recorded date, are not in the line
list. With an `entry` event, only individuals whose entry event is on or
before `obs_time` are in the line list.

## Usage

``` r
simulate_chronodist(
  n,
  delays,
  mean,
  sd,
  start,
  end,
  growth = 0,
  pathway_probs = NULL,
  prop_missing = 0.2,
  prob_error = 0.05,
  obs_time = NULL,
  date_min = start,
  entry = NULL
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

- start, end:

  First and last possible dates of the root event.

- growth:

  Daily exponential growth rate of root events.

- pathway_probs:

  Probabilities of each pathway in `delays`. Defaults to equal.

- prop_missing, prob_error:

  Probability a date is missing, and that a recorded date is wrong.
  `prop_missing` may also give one probability per event, named by event
  or in the event order of `delays`.

- obs_time:

  The date the line list is extracted. Defaults to the latest true date,
  giving a retrospective line list.

- date_min:

  Earliest date an erroneous date can take. Defaults to `start`.

- entry:

  Optional name of the event that puts an individual in the line list,
  such as hospital admission. It must be in every pathway. `NULL` uses
  the root event.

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
#> 1  1     all 2025-01-06 2025-01-10 2025-01-11
#> 2  2     all 2025-02-07 2025-02-09 2025-02-11
#> 3  3     all       <NA> 2025-01-13 2025-01-14
#> 4  4     all       <NA> 2025-01-04 2025-01-07
#> 5  5     all 2025-01-29 2025-02-06 2025-01-31
#> 6  6     all 2025-01-31 2025-02-05 2025-02-07
```
