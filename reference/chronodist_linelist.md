# Imputed line lists

There is no single corrected line list, only a posterior over the true
dates. Each imputed line list is one joint posterior draw of every
person's true dates, so the delays within a person are consistent. Run
the analysis on each imputation and pool the results, for example with
Rubin's rules as in `mice::pool()`.

## Usage

``` r
chronodist_linelist(object, data, m = 10, summary = c("none", "median"), ...)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- data:

  The `epidist_chronodist_model` the model was fitted to, with one row
  per individual. `fit$data` is aggregated to unique patterns, so pass
  the data from
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
  instead.

- m:

  Number of imputations, each from a different posterior draw. If the
  fit has fewer draws, it warns and uses all of them.

- summary:

  `"none"`, the default, for `m` imputed line lists, or `"median"` for a
  single best guess.

- ...:

  With `summary = "median"`, passed to
  [`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
  for example `ndraws`.

## Value

By default a data frame in long format with one row per imputation and
person. Columns are `.imputation`, `.chain`, `.iteration`, `.draw`,
`id`, `pathway` and one date column per event. With `summary = "median"`
a data frame with one row per person and, for each event, the corrected
date and its status.

## Details

An unrecorded event that has not happened by the observation time in a
draw stays `NA` in that imputation.

`summary = "median"` instead returns a single best guess in the style of
`chronofix_linelist()`. Recorded dates are kept unless they are highly
likely errors, in which case the posterior median true date replaces
them. Missing dates are imputed with the posterior median when the event
has probably happened. This understates the uncertainty, so it warns.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_root_draws.md)

## Examples

``` r
# \dontrun{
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
#> Aggregated 99 individuals to 97 unique patterns.
#> Compiling Stan program...
#> Start sampling
head(chronodist_linelist(fit, data, m = 5))
#>   .imputation .chain .iteration .draw id pathway      onset     report
#> 1           1     NA         NA     1  1     all 2025-01-29 2025-02-01
#> 2           1     NA         NA     1  2     all 2025-02-17 2025-02-20
#> 3           1     NA         NA     1  3     all 2025-02-07 2025-02-09
#> 4           1     NA         NA     1  4     all 2025-01-08 2025-01-16
#> 5           1     NA         NA     1  5     all 2025-01-07 2025-01-09
#> 6           1     NA         NA     1  6     all 2025-02-25 2025-02-28
#>         hosp
#> 1 2025-02-02
#> 2 2025-02-20
#> 3 2025-02-10
#> 4 2025-01-12
#> 5 2025-01-09
#> 6 2025-03-06
chronodist_linelist(fit, data, summary = "median")
#> Warning: A single best-guess line list understates the uncertainty in the corrected and
#> imputed dates.
#> ℹ Use the default imputations and pool results over them.
#>    id pathway      onset        onset_status     report       report_status
#> 1   1     all 2025-01-30     Imputed missing 2025-02-01             Correct
#> 2   2     all 2025-02-17             Correct 2025-02-20             Correct
#> 3   3     all 2025-02-07             Correct 2025-02-09             Correct
#> 4   4     all 2025-01-08             Correct 2025-01-16             Correct
#> 5   5     all 2025-01-06     Imputed missing 2025-01-09             Correct
#> 6   6     all 2025-02-25             Correct 2025-02-28             Correct
#> 7   7     all 2025-02-17             Correct 2025-02-18             Correct
#> 8   8     all 2025-02-28             Correct 2025-03-04             Correct
#> 9   9     all 2025-02-21             Correct 2025-02-24     Imputed missing
#> 10 10     all 2025-02-04     Imputed missing 2025-02-06             Correct
#> 11 11     all 2025-02-04             Correct 2025-02-08             Correct
#> 12 12     all 2025-01-10     Imputed missing 2025-01-18      Possible error
#> 13 13     all 2025-01-14             Correct 2025-01-17             Correct
#> 14 14     all 2025-02-24             Correct 2025-02-27             Correct
#> 15 15     all 2025-02-18             Correct 2025-02-21             Correct
#> 16 16     all 2025-01-28             Correct 2025-01-31             Correct
#> 17 17     all 2025-01-16             Correct 2025-01-18             Correct
#> 18 18     all 2025-01-01        Likely error 2025-01-17     Imputed missing
#> 19 19     all 2025-01-24     Imputed missing 2025-01-31             Correct
#> 20 20     all 2025-02-12             Correct 2025-02-13             Correct
#> 21 21     all 2025-01-11     Imputed missing 2025-01-13      Possible error
#> 22 22     all 2025-01-26     Imputed missing 2025-01-28             Correct
#> 23 23     all 2025-01-10             Correct 2025-01-13             Correct
#> 24 24     all 2025-01-15     Imputed missing 2025-01-18     Imputed missing
#> 25 25     all 2025-01-09      Possible error 2025-01-12     Imputed missing
#> 26 26     all 2025-02-09             Correct 2025-02-12     Imputed missing
#> 27 27     all 2025-02-16     Imputed missing 2025-02-18             Correct
#> 28 28     all 2025-01-08             Correct 2025-01-11             Correct
#> 29 29     all 2025-02-04 Highly likely error 2025-02-08             Correct
#> 30 30     all 2025-02-10             Correct 2025-02-11             Correct
#> 31 31     all 2025-01-10             Correct 2025-01-12             Correct
#> 32 32     all 2025-02-07             Correct 2025-02-09             Correct
#> 33 33     all 2025-01-21             Correct 2025-01-24             Correct
#> 34 34     all 2025-02-07             Correct 2025-02-09             Correct
#> 35 35     all 2025-03-01             Correct 2025-03-03 Highly likely error
#> 36 36     all 2025-01-09             Correct 2025-01-10             Correct
#> 37 37     all 2025-02-07             Correct 2025-02-13             Correct
#> 38 38     all 2025-02-22             Correct 2025-02-25             Correct
#> 39 39     all 2025-02-09     Imputed missing 2025-02-11     Imputed missing
#> 40 40     all 2025-01-28             Correct 2025-01-31 Highly likely error
#> 41 41     all 2025-02-16             Correct 2025-02-18             Correct
#> 42 42     all 2025-02-17             Correct 2025-02-21             Correct
#> 43 43     all 2025-02-25             Correct 2025-02-26             Correct
#> 44 44     all 2025-02-22             Correct 2025-02-24     Imputed missing
#> 45 45     all 2025-01-06     Imputed missing 2025-01-08             Correct
#> 46 46     all 2025-01-17 Highly likely error 2025-01-21             Correct
#> 47 47     all 2025-02-07             Correct 2025-02-10     Imputed missing
#> 48 48     all 2025-01-08             Correct 2025-01-16             Correct
#> 49 49     all 2025-02-18             Correct 2025-02-21             Correct
#> 50 50     all 2025-02-16             Correct 2025-02-20             Correct
#> 51 51     all 2025-01-23             Correct 2025-01-26             Correct
#> 52 52     all 2025-02-15             Correct 2025-02-19             Correct
#> 53 53     all 2025-02-04             Correct 2025-02-10             Correct
#> 54 54     all 2025-01-16             Correct 2025-01-18             Correct
#> 55 55     all 2025-01-04             Correct 2025-01-07             Correct
#> 56 56     all 2025-01-15             Correct 2025-01-18             Correct
#> 57 57     all 2025-02-18             Correct 2025-02-20             Correct
#> 58 58     all 2025-02-24             Correct 2025-02-28             Correct
#> 59 59     all 2025-02-22             Correct 2025-02-25 Highly likely error
#> 60 60     all 2025-01-05             Correct 2025-01-08             Correct
#> 61 61     all 2025-01-30             Correct 2025-02-02 Highly likely error
#> 62 62     all 2025-02-12             Correct 2025-02-13             Correct
#> 63 63     all 2025-01-21             Correct 2025-01-24             Correct
#> 64 64     all 2025-02-14      Possible error 2025-02-17     Imputed missing
#> 65 65     all 2025-02-15             Correct 2025-02-19             Correct
#> 66 66     all 2025-01-03             Correct 2025-01-06     Imputed missing
#> 67 67     all 2025-02-07             Correct 2025-02-13             Correct
#> 68 68     all 2025-01-07             Correct 2025-01-08             Correct
#> 69 69     all 2025-02-22             Correct 2025-02-25     Imputed missing
#> 70 70     all 2025-03-01             Correct 2025-03-02             Correct
#> 71 71     all 2025-01-28             Correct 2025-01-31     Imputed missing
#> 72 72     all 2025-02-20             Correct 2025-02-23             Correct
#> 73 73     all 2025-01-05             Correct 2025-01-09             Correct
#> 74 74     all 2025-02-23             Correct 2025-02-26     Imputed missing
#> 75 75     all 2025-02-12             Correct 2025-02-17             Correct
#> 76 76     all 2025-02-09     Imputed missing 2025-02-12     Imputed missing
#> 77 77     all 2025-01-18     Imputed missing 2025-01-20             Correct
#> 78 78     all 2025-01-25             Correct 2025-01-28     Imputed missing
#> 79 79     all 2025-02-10      Possible error 2025-01-05        Likely error
#> 80 80     all 2025-02-10      Possible error 2025-02-13     Imputed missing
#> 81 81     all 2025-02-21             Correct 2025-02-22             Correct
#> 82 82     all 2025-02-20     Imputed missing 2025-02-23     Imputed missing
#> 83 83     all 2025-03-01             Correct 2025-03-03             Correct
#> 84 84     all 2025-03-01             Correct 2025-03-03             Correct
#> 85 85     all 2025-02-16     Imputed missing 2025-02-22             Correct
#> 86 86     all 2025-02-22             Correct 2025-02-27             Correct
#> 87 87     all 2025-01-28             Correct 2025-01-31             Correct
#> 88 88     all 2025-01-11     Imputed missing 2025-01-14             Correct
#> 89 89     all 2025-01-22             Correct 2025-01-25     Imputed missing
#> 90 90     all 2025-01-12             Correct 2025-01-13             Correct
#> 91 91     all 2025-01-03             Correct 2025-01-04             Correct
#> 92 92     all 2025-02-15             Correct 2025-03-02        Likely error
#> 93 93     all 2025-01-22             Correct 2025-01-26             Correct
#> 94 94     all 2025-02-19             Correct 2025-02-22             Correct
#> 95 95     all 2025-02-03             Correct 2025-02-05             Correct
#> 96 96     all 2025-02-23             Correct 2025-02-26             Correct
#> 97 97     all 2025-01-26             Correct 2025-01-28             Correct
#> 98 98     all 2025-02-05             Correct 2025-02-07             Correct
#> 99 99     all 2025-02-09      Possible error 2025-02-12     Imputed missing
#>          hosp         hosp_status
#> 1  2025-02-02             Correct
#> 2  2025-02-20             Correct
#> 3  2025-02-11     Imputed missing
#> 4  2025-01-12             Correct
#> 5  2025-01-09             Correct
#> 6  2025-03-06             Correct
#> 7  2025-02-21             Correct
#> 8  2025-03-06             Correct
#> 9  2025-02-24             Correct
#> 10 2025-02-11             Correct
#> 11 2025-02-10             Correct
#> 12 2025-01-12      Possible error
#> 13 2025-01-18             Correct
#> 14 2025-03-05             Correct
#> 15 2025-02-21     Imputed missing
#> 16 2025-01-30             Correct
#> 17 2025-01-18             Correct
#> 18 2025-01-20      Possible error
#> 19 2025-01-26      Possible error
#> 20 2025-02-18             Correct
#> 21 2025-01-14     Imputed missing
#> 22 2025-02-01             Correct
#> 23 2025-01-13             Correct
#> 24 2025-01-18             Correct
#> 25 2025-01-23      Possible error
#> 26 2025-02-12             Correct
#> 27 2025-02-26             Correct
#> 28 2025-01-11             Correct
#> 29 2025-02-07             Correct
#> 30 2025-02-12             Correct
#> 31 2025-01-15             Correct
#> 32 2025-02-10             Correct
#> 33 2025-01-30             Correct
#> 34 2025-02-11             Correct
#> 35 2025-03-07             Correct
#> 36 2025-01-13     Imputed missing
#> 37 2025-02-10             Correct
#> 38 2025-02-27             Correct
#> 39 2025-02-12             Correct
#> 40 2025-01-31             Correct
#> 41 2025-02-20             Correct
#> 42 2025-02-24             Correct
#> 43 2025-02-27             Correct
#> 44 2025-03-02             Correct
#> 45 2025-01-09             Correct
#> 46 2025-01-20             Correct
#> 47 2025-02-11             Correct
#> 48 2025-01-12             Correct
#> 49 2025-02-20             Correct
#> 50 2025-02-24             Correct
#> 51 2025-01-25             Correct
#> 52 2025-02-18             Correct
#> 53 2025-02-07             Correct
#> 54 2025-01-19             Correct
#> 55 2025-01-08 Highly likely error
#> 56 2025-01-19     Imputed missing
#> 57 2025-02-20             Correct
#> 58 2025-02-26             Correct
#> 59 2025-02-27             Correct
#> 60 2025-01-07             Correct
#> 61 2025-02-02             Correct
#> 62 2025-02-19             Correct
#> 63 2025-01-23             Correct
#> 64 2025-02-18     Imputed missing
#> 65 2025-02-18             Correct
#> 66 2025-01-09             Correct
#> 67 2025-02-11     Imputed missing
#> 68 2025-01-11             Correct
#> 69 2025-02-26             Correct
#> 70 2025-03-05             Correct
#> 71 2025-02-01             Correct
#> 72 2025-02-24             Correct
#> 73 2025-01-07             Correct
#> 74 2025-02-25             Correct
#> 75 2025-02-15             Correct
#> 76 2025-02-13      Possible error
#> 77 2025-01-23             Correct
#> 78 2025-01-30             Correct
#> 79 2025-02-13     Imputed missing
#> 80 2025-02-14     Imputed missing
#> 81 2025-02-26             Correct
#> 82 2025-02-24             Correct
#> 83 2025-03-03             Correct
#> 84       <NA>    Not yet happened
#> 85 2025-02-19             Correct
#> 86 2025-02-24             Correct
#> 87 2025-02-04             Correct
#> 88 2025-01-14             Correct
#> 89 2025-01-27             Correct
#> 90 2025-01-15     Imputed missing
#> 91 2025-01-07             Correct
#> 92 2025-02-19             Correct
#> 93 2025-01-31             Correct
#> 94 2025-02-24             Correct
#> 95 2025-02-15      Possible error
#> 96 2025-02-25             Correct
#> 97 2025-01-30     Imputed missing
#> 98 2025-02-09             Correct
#> 99 2025-02-13     Imputed missing
# }
```
