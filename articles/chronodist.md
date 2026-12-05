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
library(ggplot2)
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
  obs_time = as.Date("2025-03-01")
)
head(sim$observed)
#>   id   pathway      onset       hosp     report      death
#> 1  1  hospital 2025-02-14 2025-02-17       <NA> 2025-02-26
#> 2  2  hospital 2025-02-28       <NA> 2025-03-01       <NA>
#> 3  3 community 2025-01-26       <NA>       <NA>       <NA>
#> 4  4  hospital 2025-01-30 2025-02-06 2025-01-31 2025-02-14
#> 5  5  hospital 2025-02-20 2025-02-23 2025-02-20       <NA>
#> 6  6 community 2025-02-18       <NA> 2025-02-19       <NA>
```

Some dates are missing and, in the hospital pathway, some later events
have not happened by 1 March. The simulation also returns the true dates
and which recorded dates are wrong.

Code

``` r

colSums(sim$error[c("onset", "report", "hosp", "death")], na.rm = TRUE)
#>  onset report   hosp  death 
#>     10     10      7      3
```

About one in twenty recorded dates is wrong, as simulated.

## 3 Prepare the data

[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
converts the line list into an `epidist` model object. We give the
pathway column and the maximum delay. By default the observation time is
the latest recorded date, and the line list is treated as real time.

Code

``` r

data <- as_epidist_chronodist_model(
  sim$observed, delays,
  pathway = "pathway", obs_time = as.Date("2025-03-01"), max_delay = 25,
  id = "id"
)
```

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
#>    Data: transformed_data (Number of observations: 256) 
#>   Draws: 2 chains, each with iter = 1000; warmup = 500; thin = 1;
#>          total post-warmup draws = 1000
#> 
#> Regression Coefficients:
#>                          Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS
#> Intercept                    0.80      0.05     0.70     0.90 1.00     1962
#> sigma_Intercept             -0.54      0.07    -0.68    -0.39 1.00     2070
#> muonsethosp_Intercept        1.27      0.05     1.18     1.36 1.00     1328
#> sigmaonsethosp_Intercept    -0.88      0.09    -1.05    -0.69 1.00     1504
#> muhospdeath_Intercept        2.10      0.07     1.96     2.25 1.00     1525
#> sigmahospdeath_Intercept    -0.65      0.11    -0.86    -0.42 1.00     1592
#> perror_Intercept            -2.96      0.22    -3.39    -2.55 1.00     1679
#> pmiss_Intercept             -1.46      0.09    -1.63    -1.29 1.00     1288
#>                          Tail_ESS
#> Intercept                     692
#> sigma_Intercept               587
#> muonsethosp_Intercept         769
#> sigmaonsethosp_Intercept      856
#> muhospdeath_Intercept         775
#> sigmahospdeath_Intercept      568
#> perror_Intercept              641
#> pmiss_Intercept               702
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
converts the delay parameters to the mean and standard deviation of each
delay.

Code

``` r

draws <- chronodist_delay_draws(fit)
summarise_draws_by(draws, by = "delay")
#>             delay variable estimate     q2.5      q50     q97.5
#> 1   hosp to death     mean 9.433627 8.038375 9.307620 11.565389
#> 2   hosp to death       sd 5.386466 3.720487 5.198930  8.136541
#> 3   onset to hosp     mean 3.893237 3.537386 3.883896  4.302256
#> 4   onset to hosp       sd 1.704175 1.339202 1.678810  2.204049
#> 5 onset to report     mean 2.635593 2.370006 2.629597  2.946807
#> 6 onset to report       sd 1.682488 1.331038 1.671610  2.153294
```

These are the means and standard deviations of the continuous delays,
before daily censoring.

Figure [5.1](#fig:delay-plot) compares the posterior of each mean with
the value used to simulate the data.

Code

``` r

ggplot(draws) +
  geom_density(aes(x = mean), fill = "grey80") +
  geom_vline(data = truth, aes(xintercept = mean), linetype = "dashed") +
  facet_wrap(vars(delay), scales = "free") +
  labs(x = "Mean delay (days)", y = "Density") +
  theme_bw()
```

![Posterior of the mean of each delay. The dashed lines show the values
used to simulate the
data.](chronodist_files/figure-html/delay-plot-1.png)

Figure 5.1: Posterior of the mean of each delay. The dashed lines show
the values used to simulate the data.

Two of the three posteriors cover the simulated mean, while the onset to
report mean is a little low in this simulation.

[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md)
gives draws of the error and missingness probabilities. Figure
[5.2](#fig:prob-plot) compares them with the values used to simulate the
data.

Code

``` r

probs <- chronodist_prob_draws(fit)
probs <- unique(probs[c(".draw", "perror", "pmiss")])
probs_long <- data.frame(
  parameter = rep(
    c("Error probability", "Missingness probability"),
    each = nrow(probs)
  ),
  value = c(probs$perror, probs$pmiss),
  stringsAsFactors = FALSE
)
prob_truth <- data.frame(
  parameter = c("Error probability", "Missingness probability"),
  value = c(0.05, 0.2),
  stringsAsFactors = FALSE
)
ggplot(probs_long) +
  geom_density(aes(x = value), fill = "grey80") +
  geom_vline(data = prob_truth, aes(xintercept = value), linetype = "dashed") +
  facet_wrap(vars(parameter), scales = "free") +
  labs(x = "Probability", y = "Density") +
  theme_bw()
```

![Posterior of the probability that a recorded date is wrong and that a
date is missing. The dashed lines show the values used to simulate the
data.](chronodist_files/figure-html/prob-plot-1.png)

Figure 5.2: Posterior of the probability that a recorded date is wrong
and that a date is missing. The dashed lines show the values used to
simulate the data.

Both posteriors cover the simulated values.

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
#> 1    1  1 hospital  onset 2025-02-14    0.01       1.00 2025-02-14 2025-02-14
#> 2    1  1 hospital   hosp 2025-02-17    0.00       1.00 2025-02-17 2025-02-17
#> 3    1  1 hospital report       <NA>      NA       0.99 2025-02-15 2025-02-15
#> 4    1  1 hospital  death 2025-02-26    0.02       1.00 2025-02-26 2025-02-26
#> 5    2  2 hospital  onset 2025-02-28    0.00       1.00 2025-02-28 2025-02-28
#> 6    2  2 hospital   hosp       <NA>      NA       0.01 2025-03-01 2025-03-01
#>        upper           status
#> 1 2025-02-14          Correct
#> 2 2025-02-17          Correct
#> 3 2025-02-25  Imputed missing
#> 4 2025-02-26          Correct
#> 5 2025-02-28          Correct
#> 6 2025-03-01 Not yet happened
table(dates$status)
#> 
#>             Correct Highly likely error     Imputed missing        Likely error 
#>                 551                  11                 145                  15 
#>    Not yet happened      Possible error 
#>                  80                  60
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
table(simulated = check$error, flagged = check$p_error >= 0.5)
#>          flagged
#> simulated FALSE TRUE
#>     FALSE   601    6
#>     TRUE     10   20
```

Most simulated errors are flagged and few correct dates are. Errors that
land close to the true date are hard to detect, as they fit the delays
almost as well.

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
#>    id   pathway      onset onset_status       hosp      hosp_status     report
#> 1   1  hospital 2025-02-14      Correct 2025-02-17          Correct 2025-02-15
#> 5   2  hospital 2025-02-28      Correct       <NA> Not yet happened 2025-03-01
#> 9   3 community 2025-01-26      Correct       <NA>             <NA> 2025-01-27
#> 11  4  hospital 2025-01-30      Correct 2025-02-06          Correct 2025-01-31
#> 15  5  hospital 2025-02-20      Correct 2025-02-23          Correct 2025-02-20
#> 19  6 community 2025-02-18      Correct       <NA>             <NA> 2025-02-19
#>      report_status      death     death_status
#> 1  Imputed missing 2025-02-26          Correct
#> 5          Correct       <NA> Not yet happened
#> 9  Imputed missing       <NA>             <NA>
#> 11         Correct 2025-02-14          Correct
#> 15         Correct       <NA> Not yet happened
#> 19         Correct       <NA>             <NA>
```

Each event now has a corrected date and a status saying where it came
from.

## 7 Next steps

- See
  [`vignette("model")`](https://samabbott.co.uk/chronodist/articles/model.md)
  for the likelihood and how it compares with `chronofix`.
- Any distributional parameter takes a `brms` formula, for example
  `brms::bf(mu ~ 1, perror ~ site, muhospdeath ~ age)`.
- With `real_time = FALSE` unrecorded dates are treated as missing at
  random, as in `chronofix`.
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
