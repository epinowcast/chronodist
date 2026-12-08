# Simulate a multi-event line list with errors, missingness, censoring and truncation

Simulates true event dates on the delay trees of `delays`, then records
them as `chronofix` does. Each daily delay is drawn with
[`primarycensored::rpcens()`](https://primarycensored.epinowcast.org/reference/rprimarycensored.html)
as the likelihood assumes: the earlier event is uniform within its day,
or follows
[`primarycensored::rexpgrowth()`](https://primarycensored.epinowcast.org/reference/expgrowth.html)
at rate `pgrowth`, and the delay is truncated at `max_delay`. Each date
that has happened by `obs_date` is missing with probability `pmiss` and
otherwise wrong with probability `perror`. A wrong date is drawn from
the error family `error`, as in
[`chronodist_family()`](https://chronodist.epinowcast.org/reference/chronodist_family.md),
between `date_min` and `obs_date`. As in the model, a uniform wrong date
may be the true date, and a kernel moves a date by up to its reach.
Events after `obs_date` have not happened yet and are not recorded.
Individuals whose root event is after `obs_date`, or who have no
recorded date, are not in the line list. With an `entry` event, only
individuals whose entry event is on or before `obs_date` are in the line
list.

## Usage

``` r
simulate_chronodist(
  n,
  delays,
  mean = NULL,
  sd = NULL,
  dpars = NULL,
  family = brms::lognormal(),
  start,
  end,
  pgrowth = 0,
  pathway_probs = NULL,
  pmiss = 0.2,
  perror = 0.05,
  error = "uniform",
  errorscale = 3,
  errorsd = 3,
  errortheta = NULL,
  obs_date = NULL,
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
  [`chronodist_delays()`](https://chronodist.epinowcast.org/reference/chronodist_delays.md)
  object.

- mean, sd:

  Mean and standard deviation of each delay, for the families they fix:
  lognormal, gamma, Weibull and exponential. A delay given in `dpars`
  can have `NA`.

- dpars:

  Optional parameters of the delays, as a list named by delay with one
  named list of parameters per delay. The names are the family's
  distributional parameters in `epidist`, such as `mu`, `sigma` and `Q`
  for
  [`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html).
  The values are before any link, each one finite number. A parameter
  with an identity link can be any number and one with another link,
  such as log, is above zero. A delay named here ignores `mean` and
  `sd`, so this simulates any family `epidist` supports.

- family:

  The family of every delay, as in
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html),
  or the output of
  [`chronodist_family()`](https://chronodist.epinowcast.org/reference/chronodist_family.md)
  to give some delays their own.

- start, end:

  First and last possible dates of the root event.

- pgrowth:

  Daily exponential growth rate of root events. It is also the growth
  rate of each delay's primary event within its day, as with
  `primary = "expgrowth"` in
  [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md).

- pathway_probs:

  Probabilities of each pathway in `delays`. Named probabilities are
  matched to the pathways by name, and every pathway needs one. Unnamed
  probabilities follow the order of the pathways in `delays`. Defaults
  to equal probabilities.

- pmiss, perror:

  Probability a date is missing, and that a recorded date is wrong, as
  in the model. Each is one probability shared by every event, or one
  per event, named by event or in the event order of `delays`.

- error:

  The error family, or several for a mixture, as in
  [`chronodist_family()`](https://chronodist.epinowcast.org/reference/chronodist_family.md).

- errorscale, errorsd:

  Scale of the Laplace kernel and standard deviation of the normal
  kernel, in days.

- errortheta:

  Mixing weights of the error families, in the order of `error` and
  summing to one. Defaults to equal weights.

- obs_date:

  The date the line list is extracted. Defaults to the latest true date,
  so every event has happened. `Inf` is the same as `NULL`.

- date_min:

  Earliest date an erroneous date can take. Defaults to `start`.

- entry:

  Optional name of the event that puts an individual in the line list,
  such as hospital admission. It must be in every pathway. `NULL` uses
  the root event.

- max_delay:

  Maximum length of each delay in days, one number or one per delay
  named by delay, as in
  [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md).
  Delays are truncated to `0` to `max_delay - 1` days. `Inf` leaves a
  delay untruncated, for every delay or for some.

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
  obs_date = as.Date("2025-02-20")
)
head(sim$observed)
#>   id pathway      onset     report       hosp
#> 1  1     all       <NA> 2025-01-31 2025-02-03
#> 2  2     all 2025-02-20       <NA>       <NA>
#> 3  3     all 2025-01-09 2025-01-22 2025-01-19
#> 4  4     all 2025-01-12 2025-02-09 2025-01-19
#> 5  5     all 2025-02-07 2025-02-10 2025-02-10
#> 6  6     all       <NA> 2025-01-13 2025-01-16

# A delay given by its parameters, here a generalised gamma
sim <- simulate_chronodist(
  50, delays,
  mean = c(3, NA), sd = c(2, NA),
  dpars = list(onsethosp = list(mu = 1.5, sigma = 0.5, Q = 1.2)),
  family = chronodist_family(onsethosp = epidist::gengamma()),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
```
