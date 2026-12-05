# Getting started with chronodist

Line lists record several dates for each person, such as symptom onset,
report, hospital admission and death. Some of these dates are missing
and some are wrong. During an outbreak, some events have not happened
yet. `chronodist` estimates the delays between events while allowing for
all three. It also gives the probability that each recorded date is
wrong and a posterior for every true date.

The model follows `chronofix` ([Knock and Nash 2026](#ref-chronofix)).
It is fitted as an `epidist` ([Howes et al. 2026](#ref-epidist)) model
with `brms` ([Bürkner 2017](#ref-brms)), so every delay, the error
probability and the missingness probability can take a `brms` formula.
See
[`vignette("model")`](https://samabbott.co.uk/chronodist/articles/model.md)
for the likelihood and how it compares with `chronofix`. For related
packages, see the
[README](https://samabbott.co.uk/chronodist/#related-packages).

This vignette is for people fitting `chronodist` for the first time. It
simulates a line list, fits the model and checks the estimates against
the truth. For the maths behind the model, read
[`vignette("model")`](https://samabbott.co.uk/chronodist/articles/model.md)
instead.

You will need:

- `chronodist` and `ggplot2` installed;
- `cmdstanr` with a working CmdStan installation, as described in the
  README;
- a few minutes for the model to fit.

Code

``` r

library(chronodist)
set.seed(101)
```

Setting a seed makes the simulated line list reproducible.

## 1 Specify the delays

We consider two pathways. In the community pathway people have an onset
and a report. In the hospital pathway they also have a hospital
admission and a death. Each row of
[`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md)
is a delay between two events, with the pathways it applies to.

Code

``` r

delays <- chronodist_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  pathway = list(c("community", "hospital"), "hospital", "hospital")
)
delays[c("from", "to", "dist", "name")]
#>    from     to      dist      name
#> 1 onset report lognormal          
#> 2 onset   hosp lognormal onsethosp
#> 3  hosp  death lognormal hospdeath
```

The onset to report delay applies to both pathways and has one set of
parameters. If it differed between pathways we would say so in its
formula, for example `mu ~ pathway`. Every delay here is lognormal, the
default.

## 2 Simulate a line list

[`simulate_chronodist()`](https://samabbott.co.uk/chronodist/reference/simulate_chronodist.md)
draws true event dates and then records them with errors and missing
dates. Each date is missing with probability 0.2 and wrong with
probability 0.05. A wrong date is uniform over the outbreak. The line
list is extracted on 1 March, so some events have not happened yet.

Code

``` r

truth <- data.frame(
  delay = c("onset to report", "onset to hosp", "hosp to death"),
  mean = c(3, 4, 8),
  sd = c(2, 2, 4),
  stringsAsFactors = FALSE
)
sim <- simulate_chronodist(
  300, delays,
  mean = truth$mean, sd = truth$sd,
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
  growth = 0.02, prop_missing = 0.2, prob_error = 0.05,
  obs_time = as.Date("2025-03-01"), max_delay = 25
)
head(sim$observed)
#>   id   pathway      onset       hosp     report death
#> 1  1  hospital 2025-02-14       <NA> 2025-02-18  <NA>
#> 2  2  hospital       <NA> 2025-01-08       <NA>  <NA>
#> 3  3 community 2025-01-26       <NA> 2025-01-28  <NA>
#> 4  4  hospital 2025-01-30       <NA> 2025-02-03  <NA>
#> 5  5  hospital 2025-02-20       <NA> 2025-02-24  <NA>
#> 6  6 community 2025-02-18       <NA> 2025-02-20  <NA>
```

Some dates are missing and, in the hospital pathway, some later events
have not happened by 1 March. The simulation also returns the true dates
and which recorded dates are wrong.

Code

``` r

colSums(sim$error[c("onset", "report", "hosp", "death")], na.rm = TRUE)
#>  onset report   hosp  death 
#>      8      9      8      6
```

About one in twenty recorded dates is wrong, as simulated.

## 3 Prepare the data

[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
converts the line list into an `epidist` model object. We give the
pathway column, the date the line list was extracted and the maximum
delay.

**Give `obs_time` if you know when the line list was extracted.**
Unrecorded events may then not have happened yet, which corrects right
truncation and adds `pmiss`. It can also name a column of per-row
extraction dates. Without `obs_time` unrecorded dates are missing at
random, as in `chronofix`.

Code

``` r

data <- as_epidist_chronodist_model(
  sim$observed, delays,
  pathway = "pathway",
  obs_time = as.Date("2025-03-01"), max_delay = 25, id = "id"
)
```

The line list was extracted while the outbreak was ongoing, so some
events have not happened yet.

Individuals with the same pathway, relative dates and covariates are
aggregated into one row with a weight. This speeds up the fit and has no
effect on the likelihood.

## 4 Fit the model

We fit with
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).
The family must match the first delay. Every distributional parameter
defaults to an intercept, so `mu ~ 1` is enough here. We use the
`cmdstanr` backend.

We run two short chains to keep this article quick. For an analysis, run
more chains and iterations, and check the diagnostics.

Code

``` r

fit <- epidist::epidist(
  data,
  formula = mu ~ 1,
  family = brms::lognormal(),
  backend = "cmdstanr",
  chains = 2, cores = 2, iter = 1000, refresh = 0
)
```

The fit takes a few minutes, and its sampler output is hidden here.

Code

``` r

summary(fit)
#>  Family: chronodist 
#>   Links: mu = identity; sigma = log; muonsethosp = identity; sigmaonsethosp = log; muhospdeath = identity; sigmahospdeath = log; perror = logit; pmiss = logit 
#> Formula: y | vreal(n) + vint(cd_pathway, cd_tobs, cd_tref, cd_win, cd_d1, cd_d2, cd_d3, cd_d4, cd_stratum) ~ 1 
#>          sigma ~ 1
#>          muonsethosp ~ 1
#>          sigmaonsethosp ~ 1
#>          muhospdeath ~ 1
#>          sigmahospdeath ~ 1
#>          perror ~ 1
#>          pmiss ~ 1
#>    Data: transformed_data (Number of observations: 243) 
#>   Draws: 2 chains, each with iter = 1000; warmup = 500; thin = 1;
#>          total post-warmup draws = 1000
#> 
#> Regression Coefficients:
#>                          Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS
#> Intercept                    0.96      0.05     0.87     1.06 1.00     1906
#> sigma_Intercept             -0.49      0.07    -0.63    -0.35 1.01     1299
#> muonsethosp_Intercept        1.37      0.06     1.26     1.49 1.00     1219
#> sigmaonsethosp_Intercept    -0.68      0.09    -0.86    -0.49 1.00     1449
#> muhospdeath_Intercept        1.92      0.05     1.82     2.03 1.00     1818
#> sigmahospdeath_Intercept    -0.84      0.10    -1.05    -0.64 1.00     1495
#> perror_Intercept            -3.10      0.24    -3.57    -2.66 1.00     1146
#> pmiss_Intercept             -1.24      0.09    -1.43    -1.06 1.00     1671
#>                          Tail_ESS
#> Intercept                     870
#> sigma_Intercept               605
#> muonsethosp_Intercept         797
#> sigmaonsethosp_Intercept      857
#> muhospdeath_Intercept         959
#> sigmahospdeath_Intercept      746
#> perror_Intercept              691
#> pmiss_Intercept               783
#> 
#> Draws were sampled using sample(hmc). For each parameter, Bulk_ESS
#> and Tail_ESS are effective sample size measures, and Rhat is the potential
#> scale reduction factor on split chains (at convergence, Rhat = 1).
```

The parameters of the second and third delays are suffixed with their
names, `onsethosp` and `hospdeath`. All R-hat values are close to one,
so the chains agree.

## 5 Delays

[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md)
gives draws of each delay’s parameters, mean and standard deviation. The
means and standard deviations come from
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html),
as for other `epidist` models.

Code

``` r

draws <- chronodist_delay_draws(fit)
```

[`plot_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_delays.md)
plots each delay’s continuous density, before daily censoring, with
`epidist`’s plot of delay draws. Figure [5.1](#fig:delay-plot) compares
them with the delays used to simulate the data.

Code

``` r

plot_chronodist_delays(draws, true_values = truth)
```

![Posterior density of each continuous delay, with its median and 90%
credible interval. The dashed lines show the delays used to simulate the
data.](chronodist_files/figure-html/delay-plot-1.png)

Figure 5.1: Posterior density of each continuous delay, with its median
and 90% credible interval. The dashed lines show the delays used to
simulate the data.

Where the model recovers a delay, its dashed line lies within the
interval.

The draws are in the long format of `tidybayes`, with `.chain`,
`.iteration` and `.draw` columns. So `ggdist` and `tidybayes` summaries
work on them directly.

Code

``` r

ggdist::median_qi(dplyr::group_by(draws, delay), mean, sd)
#> # A tibble: 3 × 10
#>   delay         mean mean.lower mean.upper    sd sd.lower sd.upper .width .point
#>   <chr>        <dbl>      <dbl>      <dbl> <dbl>    <dbl>    <dbl>  <dbl> <chr> 
#> 1 hosp to dea…  7.48       6.73       8.50  3.35     2.61     4.61   0.95 median
#> 2 onset to ho…  4.49       4.03       5.13  2.42     1.87     3.29   0.95 median
#> 3 onset to re…  3.15       2.84       3.60  2.12     1.67     2.78   0.95 median
#> # ℹ 1 more variable: .interval <chr>
```

[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md)
gives draws of the error and missingness probabilities.
[`plot_chronodist_probs()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_probs.md)
shows their 50% and 90% credible intervals with `ggdist`. Figure
[5.2](#fig:prob-plot) compares them with the values used to simulate the
data.

Code

``` r

probs <- chronodist_prob_draws(fit)
plot_chronodist_probs(probs, true_values = c(perror = 0.05, pmiss = 0.2))
```

![Posterior median and 50% and 90% credible intervals of the probability
that a recorded date is wrong and that a date is missing. The hollow
points show the values used to simulate the
data.](chronodist_files/figure-html/prob-plot-1.png)

Figure 5.2: Posterior median and 50% and 90% credible intervals of the
probability that a recorded date is wrong and that a date is missing.
The hollow points show the values used to simulate the data.

Where the model recovers a probability, its hollow point lies within the
interval.

## 6 Correct the dates

[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
samples each person’s true dates for a set of posterior draws. It
returns the probability each recorded date is wrong, the probability
each event has happened and an estimate of each true date.

Code

``` r

dates <- chronodist_dates(fit, data, ndraws = 100)
head(dates)
#>   .row id  pathway  event   recorded p_error p_happened   estimate      lower
#> 1    1  1 hospital  onset 2025-02-14    0.00       1.00 2025-02-14 2025-02-14
#> 2    1  1 hospital   hosp       <NA>      NA       0.93 2025-02-17 2025-02-16
#> 3    1  1 hospital report 2025-02-18    0.00       1.00 2025-02-18 2025-02-18
#> 4    1  1 hospital  death       <NA>      NA       0.44 2025-02-24 2025-02-19
#> 5    2  2 hospital  onset       <NA>      NA       1.00 2025-01-04 2024-12-27
#> 6    2  2 hospital   hosp 2025-01-08    0.08       1.00 2025-01-08 2025-01-08
#>        upper           status
#> 1 2025-02-14          Correct
#> 2 2025-02-26  Imputed missing
#> 3 2025-02-18          Correct
#> 4 2025-03-01 Not yet happened
#> 5 2025-02-09  Imputed missing
#> 6 2025-02-11   Possible error
```

*Not yet happened* marks unrecorded events that probably had not
happened by the observation time, rather than being missing.

We can check the flags against the errors we simulated.

Code

``` r

sim_err <- stats::reshape(
  sim$error,
  direction = "long", idvar = "id",
  varying = c("onset", "report", "hosp", "death"),
  v.names = "error", timevar = "event",
  times = c("onset", "report", "hosp", "death")
)
check <- merge(dates, sim_err[c("id", "event", "error")], by = c("id", "event"))
check <- check[!is.na(check$recorded), ]
flagged <- check$p_error >= 0.5
```

Of the 31 simulated errors, 16 are flagged with an error probability of
at least 0.5. So are 4 of the 595 correct dates. Errors that land close
to the true date are hard to detect, as they fit the delays almost as
well.

[`plot_chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_dates.md)
plots the corrected dates of people with a likely error. Figure
[6.1](#fig:dates-plot) shows each likely error moved to its estimate,
alongside the person’s other dates.

Code

``` r

plot_chronodist_dates(dates, obs_time = as.Date("2025-03-01"))
```

![Dates of people with a likely error. Grey crosses are likely wrong
recorded dates, with arrows to their estimates. Estimates and imputed
dates have thin 95% intervals. Open triangles mark events that have
probably not happened by the observation time, the dashed
line.](chronodist_files/figure-html/dates-plot-1.png)

Figure 6.1: Dates of people with a likely error. Grey crosses are likely
wrong recorded dates, with arrows to their estimates. Estimates and
imputed dates have thin 95% intervals. Open triangles mark events that
have probably not happened by the observation time, the dashed line.

[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md)
returns a corrected line list with one row per person. Recorded dates
that are highly likely errors are replaced by the most likely true date.
Missing dates are imputed when the event has probably happened.

**The corrected line list is a single best guess.** It drops the
uncertainty in each corrected and imputed date. Analyses run on it as if
it were observed data will be overconfident. For downstream inference,
use the probabilities and intervals from
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
or repeat the analysis over many posterior draws of the true dates.

Code

``` r

head(chronodist_linelist(dates))
#>    id   pathway      onset    onset_status       hosp     hosp_status
#> 1   1  hospital 2025-02-14         Correct 2025-02-17 Imputed missing
#> 5   2  hospital 2025-01-04 Imputed missing 2025-01-08  Possible error
#> 9   3 community 2025-01-26         Correct       <NA>            <NA>
#> 11  4  hospital 2025-01-30         Correct 2025-02-03 Imputed missing
#> 15  5  hospital 2025-02-20         Correct 2025-02-25 Imputed missing
#> 19  6 community 2025-02-18         Correct       <NA>            <NA>
#>        report   report_status      death     death_status
#> 1  2025-02-18         Correct       <NA> Not yet happened
#> 5  2025-01-08 Imputed missing 2025-01-16  Imputed missing
#> 9  2025-01-28         Correct       <NA>             <NA>
#> 11 2025-02-03         Correct 2025-02-09  Imputed missing
#> 15 2025-02-24         Correct       <NA> Not yet happened
#> 19 2025-02-20         Correct       <NA>             <NA>
```

Each event now has a corrected date and a status saying where it came
from.

## 7 Next steps

- See
  [`vignette("model")`](https://samabbott.co.uk/chronodist/articles/model.md)
  for the likelihood and how it compares with `chronofix`.
- Any distributional parameter takes a `brms` formula, for example
  `brms::bf(mu ~ 1, perror ~ site, muhospdeath ~ age)`.
- Without `obs_time` unrecorded dates are treated as missing at random,
  as in `chronofix`.
- For a line list defined by a later event, such as hospital admission,
  give that event as `entry` in
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).
- See the [Ebola case
  study](https://samabbott.co.uk/chronodist/articles/ebola.html) for a
  fit to real data alongside `chronofix`.

## References

Bürkner, Paul-Christian. 2017. “brms: An R Package for Bayesian
Multilevel Models Using Stan.” *Journal of Statistical Software* 80 (1):
1–28. <https://doi.org/10.18637/jss.v080.i01>.

Howes, Adam, Sang Woo Park, and Sam Abbott. 2026. *Epidist: Estimate
Epidemiological Delay Distributions with ’Brms’*.
<https://doi.org/10.5281/zenodo.14213017>.

Knock, Ed, and Rebecca Nash. 2026. *Chronofix: Probabilistic Line List
Date Correction and Delay Estimation*.
<https://github.com/epic-ic/chronofix>.
