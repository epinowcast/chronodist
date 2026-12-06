# Imputed line lists

There is no single corrected line list, only a posterior over the true
dates. Each imputed line list is one joint posterior draw of every
person's true dates, so the delays within a person are consistent. Run
the analysis on each imputation and pool the results, for example with
Rubin's rules as in `mice::pool()`.

## Usage

``` r
chronodist_linelist(fit, data, m = 10, summary = c("none", "median"), ...)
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
#> Aggregated 100 individuals to 98 unique patterns.
#> Compiling Stan program...
#> Start sampling
head(chronodist_linelist(fit, data, m = 5))
#>   .imputation .chain .iteration .draw id pathway      onset     report
#> 1           1      1        484   484  1     all 2025-01-03 2025-01-06
#> 2           1      1        484   484  2     all 2025-01-11 2025-01-15
#> 3           1      1        484   484  3     all 2025-01-05 2025-01-08
#> 4           1      1        484   484  4     all 2025-01-26 2025-01-28
#> 5           1      1        484   484  5     all 2025-01-12 2025-01-14
#> 6           1      1        484   484  6     all 2025-01-20 2025-01-25
#>         hosp
#> 1 2025-01-05
#> 2 2025-01-19
#> 3 2025-01-14
#> 4 2025-01-27
#> 5 2025-01-15
#> 6 2025-02-03
chronodist_linelist(fit, data, summary = "median")
#> Warning: A single best-guess line list understates the uncertainty in the corrected and
#> imputed dates.
#> ℹ Use the default imputations and pool results over them.
#>      id pathway      onset        onset_status     report       report_status
#> 1     1     all 2025-01-03             Correct 2025-01-06             Correct
#> 4     2     all 2025-01-15     Imputed missing 2025-01-18     Imputed missing
#> 7     3     all 2025-01-06 Highly likely error 2025-01-08             Correct
#> 10    4     all 2025-01-26             Correct 2025-01-28     Imputed missing
#> 13    5     all 2025-01-12             Correct 2025-01-14             Correct
#> 16    6     all 2025-01-20             Correct 2025-01-25             Correct
#> 19    7     all 2025-01-20             Correct 2025-01-23             Correct
#> 22    8     all 2025-02-16             Correct 2025-02-19             Correct
#> 25    9     all 2025-01-10      Possible error 2025-01-13     Imputed missing
#> 28   10     all 2025-01-03             Correct 2025-01-04             Correct
#> 31   11     all 2025-01-01             Correct 2025-01-03 Highly likely error
#> 34   12     all 2025-02-26             Correct 2025-02-28             Correct
#> 37   13     all 2025-02-25      Possible error 2025-02-27             Correct
#> 40   14     all 2025-01-13             Correct 2025-01-14             Correct
#> 43   15     all 2025-02-17             Correct 2025-02-19             Correct
#> 46   16     all 2025-01-02             Correct 2025-01-04     Imputed missing
#> 49   17     all 2025-02-18     Imputed missing 2025-02-21             Correct
#> 52   18     all 2025-02-04 Highly likely error 2025-02-06             Correct
#> 55   19     all 2025-03-01     Imputed missing 2025-03-03             Correct
#> 58   20     all 2025-01-29     Imputed missing 2025-02-04             Correct
#> 61   21     all 2025-02-06             Correct 2025-02-08             Correct
#> 64   22     all 2025-02-04             Correct 2025-02-06             Correct
#> 67   23     all 2025-01-24      Possible error 2025-01-29             Correct
#> 70   24     all 2025-02-03             Correct 2025-02-04             Correct
#> 73   25     all 2025-02-24             Correct 2025-02-26             Correct
#> 76   26     all 2025-01-18             Correct 2025-01-19             Correct
#> 79   27     all 2025-02-01             Correct 2025-02-19        Likely error
#> 82   28     all 2025-01-14             Correct 2025-01-15             Correct
#> 85   29     all 2025-01-19             Correct 2025-01-21     Imputed missing
#> 88   30     all 2025-02-05             Correct 2025-02-07     Imputed missing
#> 91   31     all 2025-01-11        Likely error 2025-01-29      Possible error
#> 94   32     all 2025-01-03             Correct 2025-01-09             Correct
#> 97   33     all 2025-02-18             Correct 2025-02-20             Correct
#> 100  34     all 2025-01-28             Correct 2025-01-29             Correct
#> 103  35     all 2025-01-18             Correct 2025-01-19             Correct
#> 106  36     all 2025-02-24     Imputed missing 2025-02-26             Correct
#> 109  37     all 2025-02-18             Correct 2025-02-19             Correct
#> 112  38     all 2025-01-24             Correct 2025-01-27             Correct
#> 115  39     all 2025-01-06      Possible error 2025-01-08     Imputed missing
#> 118  40     all 2025-01-10      Possible error 2025-01-12     Imputed missing
#> 121  41     all 2025-01-25             Correct 2025-01-29             Correct
#> 124  42     all 2025-01-21     Imputed missing 2025-01-23             Correct
#> 127  43     all 2025-01-17             Correct 2025-01-22             Correct
#> 130  44     all 2025-01-15             Correct 2025-01-17     Imputed missing
#> 133  45     all 2025-01-06             Correct 2025-01-07             Correct
#> 136  46     all 2025-01-07             Correct 2025-01-11             Correct
#> 139  47     all 2025-02-20             Correct 2025-02-23             Correct
#> 142  48     all 2025-01-30      Possible error 2025-02-08      Possible error
#> 145  49     all 2025-01-17             Correct 2025-01-19             Correct
#> 148  50     all 2025-02-26     Imputed missing 2025-02-28             Correct
#> 151  51     all 2025-02-18     Imputed missing 2025-02-20             Correct
#> 154  52     all 2025-01-03      Possible error 2025-01-06     Imputed missing
#> 157  53     all 2025-02-21             Correct 2025-02-25             Correct
#> 160  54     all 2025-02-21             Correct 2025-02-23 Highly likely error
#> 163  55     all 2025-01-20             Correct 2025-01-26             Correct
#> 166  56     all 2025-01-14     Imputed missing 2025-01-16             Correct
#> 169  57     all 2025-01-04     Imputed missing 2025-01-06             Correct
#> 172  58     all 2025-02-28      Possible error 2025-01-04        Likely error
#> 175  59     all 2025-02-03     Imputed missing 2025-02-08             Correct
#> 178  60     all 2025-02-21             Correct 2025-02-23             Correct
#> 181  61     all 2025-02-01             Correct 2025-02-08             Correct
#> 184  62     all 2025-02-02             Correct 2025-02-04             Correct
#> 187  63     all 2025-01-02      Possible error 2025-01-04     Imputed missing
#> 190  64     all 2025-02-27             Correct 2025-03-01             Correct
#> 193  65     all 2025-02-11      Possible error 2025-02-14     Imputed missing
#> 196  66     all 2025-02-17             Correct 2025-02-19     Imputed missing
#> 199  67     all 2025-02-24 Highly likely error 2025-02-26             Correct
#> 202  68     all 2025-01-01             Correct 2025-01-03             Correct
#> 205  69     all 2025-02-24             Correct 2025-02-27             Correct
#> 208  70     all 2025-01-15             Correct 2025-01-17             Correct
#> 211  71     all 2025-01-07             Correct 2025-01-09             Correct
#> 214  72     all 2025-01-28             Correct 2025-01-29             Correct
#> 217  73     all 2025-02-08             Correct 2025-02-10             Correct
#> 220  74     all 2025-01-21             Correct 2025-01-22             Correct
#> 223  75     all 2025-01-03     Imputed missing 2025-01-09             Correct
#> 226  76     all 2025-01-03             Correct 2025-01-06             Correct
#> 229  77     all 2025-01-07             Correct 2025-01-09             Correct
#> 232  78     all 2025-02-14             Correct 2025-02-16             Correct
#> 235  79     all 2025-01-28             Correct 2025-01-31     Imputed missing
#> 238  80     all 2025-01-07     Imputed missing 2025-01-09             Correct
#> 241  81     all 2025-01-15             Correct 2025-01-17 Highly likely error
#> 244  82     all 2025-01-22             Correct 2025-01-24             Correct
#> 247  83     all 2025-01-05             Correct 2025-01-13      Possible error
#> 250  84     all 2025-02-12             Correct 2025-02-14             Correct
#> 253  85     all 2025-01-06             Correct 2025-01-10             Correct
#> 256  86     all 2025-02-16             Correct 2025-02-19     Imputed missing
#> 259  87     all 2025-02-24             Correct 2025-02-26     Imputed missing
#> 262  88     all 2025-02-27             Correct 2025-03-03             Correct
#> 265  89     all 2025-01-15      Possible error 2025-01-17     Imputed missing
#> 268  90     all 2025-01-24     Imputed missing 2025-01-27             Correct
#> 271  91     all 2025-02-05     Imputed missing 2025-02-07     Imputed missing
#> 274  92     all 2025-01-15     Imputed missing 2025-01-18     Imputed missing
#> 277  93     all 2025-01-23             Correct 2025-01-24             Correct
#> 280  94     all 2025-01-29             Correct 2025-02-03             Correct
#> 283  95     all 2025-02-14             Correct 2025-02-16             Correct
#> 286  96     all 2025-01-24             Correct 2025-01-27             Correct
#> 289  97     all 2025-01-30             Correct 2025-02-01     Imputed missing
#> 292  98     all 2025-01-02             Correct 2025-01-06             Correct
#> 295  99     all 2025-02-08             Correct 2025-02-12             Correct
#> 298 100     all 2025-02-05             Correct 2025-02-08             Correct
#>           hosp         hosp_status
#> 1   2025-01-05             Correct
#> 4   2025-01-19             Correct
#> 7   2025-01-14             Correct
#> 10  2025-01-27             Correct
#> 13  2025-01-15             Correct
#> 16  2025-01-24     Imputed missing
#> 19  2025-01-22             Correct
#> 22  2025-02-22             Correct
#> 25  2025-01-14     Imputed missing
#> 28  2025-01-07             Correct
#> 31  2025-01-09             Correct
#> 34  2025-03-01             Correct
#> 37  2025-02-25      Possible error
#> 40  2025-01-17             Correct
#> 43  2025-02-24             Correct
#> 46  2025-01-05             Correct
#> 49  2025-02-21             Correct
#> 52  2025-02-09             Correct
#> 55        <NA>    Not yet happened
#> 58  2025-02-01             Correct
#> 61  2025-02-10             Correct
#> 64  2025-02-10             Correct
#> 67  2025-01-28 Highly likely error
#> 70  2025-02-08             Correct
#> 73  2025-03-01             Correct
#> 76  2025-01-26             Correct
#> 79  2025-02-04             Correct
#> 82  2025-01-19             Correct
#> 85  2025-01-23             Correct
#> 88  2025-02-11             Correct
#> 91  2025-01-25     Imputed missing
#> 94  2025-01-06             Correct
#> 97  2025-02-20             Correct
#> 100 2025-02-01             Correct
#> 103 2025-01-21             Correct
#> 106 2025-03-05             Correct
#> 109 2025-02-22     Imputed missing
#> 112 2025-01-29     Imputed missing
#> 115 2025-01-10     Imputed missing
#> 118 2025-01-14     Imputed missing
#> 121 2025-02-01             Correct
#> 124 2025-01-27             Correct
#> 127 2025-01-22             Correct
#> 130 2025-01-18             Correct
#> 133 2025-01-10             Correct
#> 136 2025-01-11             Correct
#> 139 2025-02-23             Correct
#> 142 2025-02-04     Imputed missing
#> 145 2025-01-25             Correct
#> 148 2025-03-03             Correct
#> 151 2025-02-22             Correct
#> 154 2025-01-19      Possible error
#> 157 2025-02-27             Correct
#> 160 2025-03-01             Correct
#> 163 2025-01-25             Correct
#> 166 2025-01-26      Possible error
#> 169 2025-01-11             Correct
#> 172       <NA>    Not yet happened
#> 175 2025-02-06             Correct
#> 178 2025-02-24             Correct
#> 181 2025-02-04             Correct
#> 184 2025-02-08             Correct
#> 187 2025-01-06     Imputed missing
#> 190       <NA>    Not yet happened
#> 193 2025-03-01      Possible error
#> 196 2025-02-19             Correct
#> 199 2025-03-03             Correct
#> 202 2025-01-15      Possible error
#> 205 2025-02-26             Correct
#> 208 2025-01-20             Correct
#> 211 2025-01-19      Possible error
#> 214 2025-02-04             Correct
#> 217 2025-02-16             Correct
#> 220 2025-01-25 Highly likely error
#> 223 2025-01-05             Correct
#> 226 2025-01-10             Correct
#> 229 2025-01-10             Correct
#> 232 2025-02-17             Correct
#> 235 2025-02-01             Correct
#> 238 2025-01-10             Correct
#> 241 2025-01-20             Correct
#> 244 2025-01-26     Imputed missing
#> 247 2025-01-07             Correct
#> 250 2025-02-17             Correct
#> 253 2025-01-11             Correct
#> 256 2025-02-22             Correct
#> 259 2025-02-26             Correct
#> 262       <NA>    Not yet happened
#> 265 2025-01-19     Imputed missing
#> 268 2025-01-27             Correct
#> 271 2025-02-10      Possible error
#> 274 2025-01-19      Possible error
#> 277 2025-01-27             Correct
#> 280 2025-01-31             Correct
#> 283 2025-02-20             Correct
#> 286 2025-01-27             Correct
#> 289 2025-02-01             Correct
#> 292 2025-01-07     Imputed missing
#> 295 2025-02-10             Correct
#> 298 2025-02-11             Correct
# }
```
