# Getting started with chronodist

Line lists record several dates for each person, such as symptom onset,
report, hospital admission and death. Some of these dates are missing
and some are wrong. During an outbreak, some events have not happened
yet. `chronodist` estimates the delays between events while allowing for
all three. It also gives the probability that each recorded date is
wrong and a posterior for every true date.

The model builds on `chronofix` ([Knock and Nash 2026](#ref-chronofix)),
compared in the [Ebola case
study](https://samabbott.co.uk/chronodist/articles/ebola.html). It is
fitted as an `epidist` ([Howes et al. 2026](#ref-epidist)) model with
`brms` ([Bürkner 2017](#ref-brms)), so every delay, the error
probability and the missingness probability can take a `brms` formula.
For related packages, see the
[README](https://samabbott.co.uk/chronodist/#resources).

It simulates a line list, fits the model and checks the estimates
against the truth. For the maths behind the model, read
[`vignette("model")`](https://samabbott.co.uk/chronodist/articles/model.md)
instead.

You will need:

- `chronodist`, `ggplot2`, `ggdist`, `dplyr` and `tidyr` installed;
- a few minutes for the model to fit.

Code

``` r

library(chronodist)
library(dplyr)
library(tidyr)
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
delays[c("from", "to", "name")]
#>    from     to        name
#> 1 onset report onsetreport
#> 2 onset   hosp   onsethosp
#> 3  hosp  death   hospdeath
```

The onset to report delay applies to both pathways and has one set of
parameters. If it differed between pathways we would say so in its
formula, for example `mu ~ pathway`.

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
  pgrowth = 0.02, pmiss = 0.2, perror = 0.05,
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

An unrecorded event may be missing or may not have happened yet, which
corrects right truncation. Give `obs_time` if you know when the line
list was extracted, otherwise it is the latest recorded date. It can
also name a column of per-row extraction dates. Use `obs_time = Inf` to
fit without truncation, so that unrecorded dates are missing only.

By default each delay gets its own `max_delay`, set from its recorded
delays as
[`?as_epidist_chronodist_model`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
describes, and a message reports each value. Give one number for every
delay, or a vector named by delay. Setting a value lower makes the fit
faster, but delays longer than it less one day are then read as wrong
dates.

Code

``` r

data <- as_epidist_chronodist_model(
  sim$observed, delays,
  pathway = "pathway",
  obs_time = as.Date("2025-03-01"), max_delay = 25, id = "id"
)
```

By default the date of each person’s first event follows a smooth curve
over time, estimated with the delays. The [model
vignette](https://samabbott.co.uk/chronodist/articles/model.html#root)
explains the curve and how to make it more flexible.

Individuals with the same pathway, relative dates and covariates are
aggregated into one row with a weight. This speeds up the fit and has no
effect on the likelihood.

## 4 Fit the model

We fit with
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).
Its family is shared by every delay, so every delay here is lognormal.
[`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md)
gives some delays a different family. Every distributional parameter
defaults to an intercept, so `mu ~ 1` is enough here. We use the default
`rstan` backend of `brms`, which needs no further setup.

We run two short chains to keep this article quick. For an analysis, run
more chains and iterations, and check the diagnostics.

Code

``` r

fit <- epidist::epidist(
  data,
  formula = mu ~ 1,
  family = brms::lognormal(),
  chains = 2, cores = 2, iter = 1000, refresh = 0
)
```

The fit takes a few minutes, and its sampler output is hidden here.

`backend = "cmdstanr"` gives faster fits. It needs CmdStan, as described
in the [README](https://samabbott.co.uk/chronodist/#installation).
Either backend can thread within chains with
`threads = brms::threading()`.

Code

``` r

summary(fit)
#>  Family: chronodist
#>   Links: mu = identity; lroot = identity; sigma = log; muonsethosp = identity; sigmaonsethosp = log; muhospdeath = identity; sigmahospdeath = log; perror = logit; pmissonset = logit; pmisshosp = logit; pmissreport = logit; pmissdeath = logit
#> Formula: y | vreal(n) + vint(cd_pathway, cd_tobs, cd_tref, cd_win, cd_d1, cd_d2, cd_d3, cd_d4, cd_stratum) ~ 1
#>          lroot ~ s(root_day, k = 5)
#>          sigma ~ 1
#>          muonsethosp ~ 1
#>          sigmaonsethosp ~ 1
#>          muhospdeath ~ 1
#>          sigmahospdeath ~ 1
#>          perror ~ 1
#>          pmissonset ~ 1
#>          pmisshosp ~ 1
#>          pmissreport ~ 1
#>          pmissdeath ~ 1
#>    Data: transformed_data (Number of observations: 356)
#>   Draws: 2 chains, each with iter = 1000; warmup = 500; thin = 1;
#>          total post-warmup draws = 1000
#>
#> Smoothing Spline Hyperparameters:
#>                        Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS
#> sds(lroot_sroot_day_1)     2.85      0.59     1.78     4.03 1.00      853
#>                        Tail_ESS
#> sds(lroot_sroot_day_1)      786
#>
#> Regression Coefficients:
#>                          Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS
#> Intercept                    0.96      0.06     0.84     1.08 1.00     1743
#> sigma_Intercept             -0.42      0.07    -0.56    -0.27 1.00     1554
#> muonsethosp_Intercept        1.36      0.06     1.24     1.47 1.00     1647
#> sigmaonsethosp_Intercept    -0.68      0.09    -0.86    -0.48 1.00     2336
#> muhospdeath_Intercept        1.94      0.05     1.84     2.05 1.00     1638
#> sigmahospdeath_Intercept    -0.81      0.10    -0.99    -0.61 1.00     1331
#> perror_Intercept            -3.39      0.24    -3.87    -2.94 1.00     1382
#> pmissonset_Intercept        -1.25      0.15    -1.53    -0.97 1.00     1835
#> pmisshosp_Intercept         -1.20      0.23    -1.65    -0.79 1.01     1631
#> pmissreport_Intercept       -1.21      0.16    -1.51    -0.90 1.00     1060
#> pmissdeath_Intercept        -1.48      0.27    -2.03    -0.99 1.00     1730
#> lroot_Intercept              0.00      0.00     0.00     0.00   NA       NA
#> lroot_sroot_day_1           22.57      5.84    12.42    34.97 1.01      592
#>                          Tail_ESS
#> Intercept                     557
#> sigma_Intercept               785
#> muonsethosp_Intercept         739
#> sigmaonsethosp_Intercept      731
#> muhospdeath_Intercept         614
#> sigmahospdeath_Intercept      680
#> perror_Intercept              748
#> pmissonset_Intercept          748
#> pmisshosp_Intercept           596
#> pmissreport_Intercept         720
#> pmissdeath_Intercept          763
#> lroot_Intercept                NA
#> lroot_sroot_day_1             563
#>
#> Draws were sampled using sampling(NUTS). For each parameter, Bulk_ESS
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

The draws have [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
and
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
methods, which draw each delay with `epidist`’s [plot of delay
draws](https://epidist.epinowcast.org/reference/plot.epidist_delay_draws.html)
in a panel of its own. `type = "delay"` plots each delay’s continuous
density, before daily censoring. Figure [5.1](#fig:delay-plot) compares
them with the delays used to simulate the data.

Code

``` r

plot(draws, type = "delay", true_values = truth)
```

![Posterior density of each continuous delay, with its median and 90%
credible interval. The dashed lines show the delays used to simulate the
data.](figures/chronodist-delay-plot-1.png)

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
#> 1 hosp to dea…  7.66       6.89       8.76  3.56     2.80     4.86   0.95 median
#> 2 onset to ho…  4.45       3.97       5.04  2.41     1.89     3.27   0.95 median
#> 3 onset to re…  3.26       2.88       3.73  2.39     1.88     3.18   0.95 median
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
truth_probs <- c(
  perror = 0.05,
  pmissonset = 0.2, pmissreport = 0.2, pmisshosp = 0.2, pmissdeath = 0.2
)
plot_chronodist_probs(probs, true_values = truth_probs)
```

![Posterior median and 50% and 90% credible intervals of the probability
that a recorded date is wrong and that a date is missing. The hollow
points show the values used to simulate the
data.](figures/chronodist-prob-plot-1.png)

Figure 5.2: Posterior median and 50% and 90% credible intervals of the
probability that a recorded date is wrong and that a date is missing.
The hollow points show the values used to simulate the data.

Where the model recovers a probability, its hollow point lies within the
interval.

## 6 Correct the dates

[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
samples each person’s true dates for a set of posterior draws. It
returns the probability each recorded date is wrong, the probability
each event has happened, and the posterior median and 95% interval of
each true date.
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md)
returns the draws themselves.

Code

``` r

dates <- chronodist_dates(fit, data, ndraws = 100)
head(dates)
#>   .row id  pathway  event   recorded p_error p_happened   estimate      lower
#> 1    1  1 hospital  onset 2025-02-14    0.01       1.00 2025-02-14 2025-02-14
#> 2    1  1 hospital   hosp       <NA>      NA       0.96 2025-02-19 2025-02-16
#> 3    1  1 hospital report 2025-02-18    0.00       1.00 2025-02-18 2025-02-18
#> 4    1  1 hospital  death       <NA>      NA       0.40 2025-02-24 2025-02-20
#> 5    2  2 hospital  onset       <NA>      NA       1.00 2025-01-05 2024-12-30
#> 6    2  2 hospital   hosp 2025-01-08    0.11       1.00 2025-01-08 2025-01-08
#>        upper           status
#> 1 2025-02-14          Correct
#> 2 2025-02-27  Imputed missing
#> 3 2025-02-18          Correct
#> 4 2025-02-28 Not yet happened
#> 5 2025-02-20  Imputed missing
#> 6 2025-02-24   Possible error
```

*Not yet happened* marks unrecorded events that probably had not
happened by the observation time, rather than being missing.

We can check the flags against the errors we simulated.

Click to expand for code to match the flags with the simulated errors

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

Of the 31 simulated errors, 14 are flagged with an error probability of
at least 0.5. So are 2 of the 595 correct dates. Errors that land close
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
line.](figures/chronodist-dates-plot-1.png)

Figure 6.1: Dates of people with a likely error. Grey crosses are likely
wrong recorded dates, with arrows to their estimates. Estimates and
imputed dates have thin 95% intervals. Open triangles mark events that
have probably not happened by the observation time, the dashed line.

[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md)
returns `m` imputed line lists, each a joint posterior draw of every
person’s true dates. Figure [6.2](#fig:linelist) shows one person’s
dates across the imputations.

Code

``` r

imputed <- chronodist_linelist(fit, data, m = 10)
```

Click to expand for code to plot one person’s imputed dates

Code

``` r

events <- c("onset", "report", "hosp", "death")
person <- stats::reshape(
  imputed[imputed$id == imputed$id[1], c(".imputation", events)],
  direction = "long", idvar = ".imputation", varying = events,
  v.names = "date", timevar = "event", times = events
)
p_linelist <- ggplot2::ggplot(
  person, ggplot2::aes(x = date, y = .imputation, colour = event)
) +
  ggplot2::geom_point(na.rm = TRUE) +
  ggplot2::labs(x = "Date", y = "Imputation", colour = "Event")
```

Code

``` r

p_linelist
```

![One person's imputed dates in each of 10 imputed line
lists.](figures/chronodist-linelist-1.png)

Figure 6.2: One person’s imputed dates in each of 10 imputed line lists.

There is no single corrected line list. Run your analysis on each
imputation and pool the results, for example with Rubin’s rules as in
`mice::pool()`.

## 7 Check the model

[`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md)
replicates every person’s recorded dates for a set of posterior draws.
It is the line list version of
[`tidybayes::add_predicted_draws()`](https://mjskay.github.io/tidybayes/reference/add_predicted_draws.html),
which `epidist` uses for [posterior predictive
checks](https://epidist.epinowcast.org/articles/faq.html#how-can-i-perform-posterior-predictive-checks).
Replicated dates can be missing, wrong or not yet happened, so comparing
them with the line list checks the whole model.

Code

``` r

pred <- chronodist_predicted_draws(fit, ndraws = 50)
```

Each row is one person, event and draw, with the `recorded` date and its
replicate `.prediction`.

Click to expand for code to plot the checks

Code

``` r

recorded <- filter(pred, .draw == min(.draw))
compare <- function(rep, obs) {
  return(bind_rows(Replicated = rep, Recorded = obs, .id = "data"))
}

delay_days <- function(x, date) {
  out <- x |>
    select(.individual, .draw, event, date = {{ date }}) |>
    pivot_wider(names_from = event, values_from = date) |>
    transmute(
      .draw,
      `onset to report` = report - onset,
      `onset to hosp` = hosp - onset,
      `hosp to death` = death - hosp
    ) |>
    pivot_longer(
      -.draw,
      names_to = "delay", values_to = "days", values_drop_na = TRUE
    ) |>
    mutate(days = as.numeric(days), delay = factor(delay, unique(delay)))
  return(out)
}
check_delays <- compare(
  delay_days(pred, .prediction), delay_days(recorded, recorded)
)
p_delays_check <- ggplot(
  check_delays,
  aes(x = days, colour = data, group = interaction(data, .draw))
) +
  geom_freqpoly(
    aes(y = after_stat(density)),
    data = filter(check_delays, data == "Replicated"),
    binwidth = 1, alpha = 0.2
  ) +
  geom_freqpoly(
    aes(y = after_stat(density)),
    data = filter(check_delays, data == "Recorded"),
    binwidth = 1, linewidth = 1
  ) +
  facet_wrap(vars(delay), scales = "free_y") +
  coord_cartesian(xlim = c(-5, 30)) +
  labs(x = "Days between recorded dates", y = "Density", colour = NULL) +
  epidist::scale_colour_epidist() +
  epidist::theme_epidist()

share_recorded <- function(x, date) {
  out <- x |>
    group_by(event, .draw) |>
    summarise(share = mean(!is.na({{ date }})), .groups = "drop")
  return(out)
}
check_missing <- compare(
  share_recorded(pred, .prediction), share_recorded(recorded, recorded)
)
p_missing_check <- ggplot(check_missing, aes(x = share, y = event)) +
  ggdist::stat_pointinterval(
    aes(colour = data),
    data = filter(check_missing, data == "Replicated")
  ) +
  geom_point(
    aes(colour = data),
    data = filter(check_missing, data == "Recorded"),
    shape = 4, size = 3, stroke = 1.5
  ) +
  scale_y_discrete(limits = rev(c("onset", "report", "hosp", "death"))) +
  labs(x = "Share of dates recorded", y = NULL, colour = NULL) +
  epidist::scale_colour_epidist() +
  epidist::theme_epidist()
```

Code

``` r

p_delays_check
```

![Days between each pair of recorded dates in the line list (thick line)
and in 50 replicated line lists (thin lines). Wrong dates give the
tails.](figures/chronodist-delays-check-1.png)

Figure 7.1: Days between each pair of recorded dates in the line list
(thick line) and in 50 replicated line lists (thin lines). Wrong dates
give the tails.

The recorded delays lie among the replicates, so the model reproduces
them (Figure [7.1](#fig:delays-check)).

Code

``` r

p_missing_check
```

![Share of each event's dates that are recorded, among people whose
pathway includes it. Crosses show the line list and intervals the 50
replicates.](figures/chronodist-missing-check-1.png)

Figure 7.2: Share of each event’s dates that are recorded, among people
whose pathway includes it. Crosses show the line list and intervals the
50 replicates.

Later events are recorded less often because some have not happened by 1
March, and the replicates show the same pattern (Figure
[7.2](#fig:missing-check)).

## 8 Next steps

- See
  [`vignette("model")`](https://samabbott.co.uk/chronodist/articles/model.md)
  for the likelihood.
- Any distributional parameter takes a `brms` formula, for example
  `brms::bf(mu ~ 1, perror ~ site, muhospdeath ~ age)`.
- For a line list defined by a later event, such as hospital admission,
  give that event as `entry` in
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).
- See the [Ebola case
  study](https://samabbott.co.uk/chronodist/articles/ebola.html) for a
  fit to real data.
- See the [real-time
  article](https://samabbott.co.uk/chronodist/articles/real-time.html)
  for fits to the data available at each date of the epidemic, with
  delays that vary over time and by country.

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
