# Ebola: comparing epidisttree with chronofix

## 1 Introduction

This article fits `epidisttree` and
[chronofix](https://epic-ic.github.io/chronofix/) to the West African
Ebola line list analysed in
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis). It
is for users who want to compare the two packages on real data. For a
first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)
instead.

### 1.1 What are we going to do in this article

1.  Load 500 cases from the line list.
2.  Fit `epidisttree` with its defaults.
3.  Fit `epidisttree` with the settings of `chronofix`.
4.  Fit `chronofix` with the settings of chronofix-analysis.
5.  Compare delays, flagged dates and imputed onsets.
6.  Fit all three to line lists of 250 to 5000 cases, and both
    `epidisttree` fits to the full line list, to compare speed.

### 1.2 What you will learn

Table [1.1](#tab:summary-table) compares the three fits.

- The fits agree on most delays. The mean onset to outcome report in
  community deaths is 23 (90% interval 12 to 38) days with `epidisttree`
  defaults, 21 (90% interval 10 to 35) with `epidisttree` with the
  settings of `chronofix` and 16 (90% interval 9.6 to 27) with
  `chronofix`.
- `epidisttree` defaults and `epidisttree` with the settings of
  `chronofix` differ in the prior on the onset date, a curve over
  calendar time against the flat prior of `chronofix`, and in the range
  of wrong dates. Comparing them shows the effect of these settings,
  which is on where missing onsets are imputed rather than on the
  delays.
- The root prior changes where onsets are imputed over the epidemic,
  most for cases recorded when incidence changes fast (Figure
  [5.2](#fig:onset-plot)). On average they fall 3.9 (90% interval 2.3 to
  7.5) days before the first recorded date with `epidisttree` defaults,
  3.5 (90% interval 2.3 to 7) with `epidisttree` with the settings of
  `chronofix` and 3.2 (90% interval 1.7 to 6.4) with `chronofix`. The
  [growth-rate
  article](https://epidisttree.epinowcast.org/articles/growth-rates.md)
  shows that the root prior matters when incidence grows or falls
  quickly.
- At 500 cases `epidisttree` gives 56 times the ESS per second of
  `chronofix` with the settings of `chronofix`, and 13 times with its
  own defaults. Both stay faster at every size from 250 to 5000 cases.
  On the full line list of 7439 cases, which we do not fit with
  `chronofix`, `epidisttree` defaults took 1867 seconds and
  `epidisttree` with the settings of `chronofix` 287 seconds.

| Measure | epidisttree, defaults | epidisttree, chronofix settings | chronofix |
|:---|:---|:---|:---|
| Community-death mean onset to outcome report (days) | 23 (90% interval 12 to 38) | 21 (90% interval 10 to 35) | 16 (90% interval 9.6 to 27) |
| P(recorded date is wrong) | 0.019 (90% interval 0.014 to 0.026) | 0.02 (90% interval 0.015 to 0.028) | 0.014 (90% interval 0.0086 to 0.02) |
| Days from imputed onset to first recorded date | 3.9 (90% interval 2.3 to 7.5) | 3.5 (90% interval 2.3 to 7) | 3.2 (90% interval 1.7 to 6.4) |
| ESS per second relative to chronofix, 500 cases | 13 | 56 | 1 |

Table 1.1: Posterior median and 90% interval of each measure by fit, and
ESS per second relative to chronofix. {.table}

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
[epidisttree and
chronofix](https://epidisttree.epinowcast.org/articles/chronofix.md).

### 1.4 Packages used in this article

We use `epidisttree`, `epidist`, `chronofix`
(`remotes::install_github("epic-ic/chronofix")`), CmdStan, `brms`,
`dplyr`, `tidyr`, `purrr`, `ggplot2`, `tidybayes` and `posterior`.

Code

``` r

library(epidisttree)
library(epidist)
library(brms)
library(posterior)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tidybayes)
```

## 2 Data

The line list is the supplementary data of Garske et al. (2017),
compiled by the WHO Ebola Response Team. We download it from
chronofix-analysis and filter it as chronofix-analysis does. Each case
has up to four dates and follows one of four pathways: community or
hospitalised, alive or dead.

Click to expand for code to download and prepare the line list

Code

``` r

url <- file.path(
  "https://raw.githubusercontent.com/epic-ic/chronofix-analysis",
  "3c1317d859772a83b46045efc48c47d153bdb808", "src", "ebola_fit",
  "rstb20160308supp1.csv"
)
events <- c("onset", "case_report", "hospitalisation", "outcome_report")
ebola <- read.csv(url) |>
  mutate(row_id = row_number()) |>
  filter(
    EpiCaseDef == "confirmed", !is.na(FinalStatus), !retrospective,
    !is.na(HospitalizedEver)
  ) |>
  transmute(
    row_id,
    country = Country,
    outcome = if_else(FinalStatus == "Dead", "dead", "alive"),
    pathway = paste(
      if_else(HospitalizedEver == "Yes", "hospitalised", "community"),
      outcome,
      sep = "-"
    ),
    onset = as.Date(DateOnset),
    case_report = as.Date(DateReport),
    hospitalisation = as.Date(DateHospitalCurrentAdmit),
    outcome_report = as.Date(DateOutcomeComp)
  ) |>
  mutate(
    outcome_report = if_else(
      pathway == "community-alive", as.Date(NA), outcome_report
    )
  ) |>
  filter(if_any(all_of(events), \(x) !is.na(x)))

# A sample within pathway, so each pathway keeps its share of cases.
sample_cases <- function(n, seed = 20161208) {
  set.seed(seed)
  # Sample each pathway in turn, keeping the line list order.
  out <- ebola |>
    mutate(.row = row_number()) |>
    group_by(pathway) |>
    slice(sample.int(n(), round(n * n() / nrow(ebola)))) |>
    ungroup() |>
    arrange(.row) |>
    select(-.row)
  return(out)
}
cases <- sample_cases(500)
# Line list sizes for the speed comparison.
sizes <- c(250, 500, 1000, 2000, 5000)
```

We use 500 of the 7439 cases, as fitting `chronofix` to all of them
takes hours.

## 3 Model

chronofix-analysis gives each pathway its own copy of every delay.
`epidisttree` defines each delay once and puts pathway differences in
the formula.

Code

``` r

hosp <- c("hospitalised-alive", "hospitalised-dead")
delays <- epidisttree_delays(
  from = c("onset", "onset", "hospitalisation", "onset"),
  to = c("case_report", "hospitalisation", "outcome_report", "outcome_report"),
  pathway = list(
    c("community-alive", "community-dead", hosp), hosp, hosp,
    "community-dead"
  ),
  name = c("report", "hosp", "outcome", "death")
)
formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1, perror ~ 1
)
# `0 + x` terms have flat priors by default.
prior <- c(
  prior(normal(2, 1), class = "b"),
  prior(normal(1, 1), class = "b", dpar = "shape"),
  prior(normal(2, 1), class = "b", dpar = "muhosp"),
  prior(normal(1, 1), class = "b", dpar = "shapehosp"),
  prior(normal(2, 1), class = "b", dpar = "muoutcome"),
  prior(normal(1, 1), class = "b", dpar = "shapeoutcome")
)
```

The three fits are:

- *epidisttree, defaults*: a smooth curve over calendar time as the
  prior on each onset date, and wrong dates over the default range;
- *epidisttree, chronofix settings*: `epidisttree` with the settings of
  `chronofix`: a flat prior on onset dates and wrong dates from 15 days
  before the earliest date;
- *chronofix*: `chronofix` itself, with the settings of
  chronofix-analysis.

Both `epidisttree` fits use `obs_date = Inf`, which turns off right
censoring and right truncation, so an unrecorded date is missing. The
probability that a date is missing then does not inform the delays, so
`epidisttree` leaves it out of the model. `chronofix` does not model
right censoring either. None of the models in this article are set up
for a real-time outbreak. For `epidisttree` set up for real-time use,
see the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html).
Both `epidisttree` fits use the default `max_delay` of each delay, which
comes from its recorded delays: onset to case report 21, onset to
hospitalisation 23, hospitalisation to outcome report 83, and onset to
outcome report 221 days. The limit for onset to outcome report covers
every recorded community-death delay, the longest of which is 168 days.
Both also use the pathway formulas above in place of the separate delays
per pathway of chronofix-analysis. Each runs two chains in parallel.

Click to expand for code to fit chronofix

Code

``` r

# Earliest recorded date of each case.
first_recorded <- function(cases, cols = events) {
  return(reduce(select(cases, all_of(cols)), pmin, na.rm = TRUE))
}

fit_chronofix <- function(cases) {
  chains <- 2
  cf_data <- cases |>
    transmute(row_id, group = pathway, across(all_of(events), as.character)) |>
    chronofix::chronofix_prepare_data(id = "row_id")
  delay_map <- data.frame(
    from = rep(c("onset", "onset", "hospitalisation"), c(5, 2, 2)),
    to = c(
      rep("case_report", 4), "outcome_report", rep("hospitalisation", 2),
      rep("outcome_report", 2)
    ),
    group = c(
      "community-alive", "community-dead", hosp, "community-dead", hosp,
      hosp
    ),
    distribution = "gamma"
  )
  control <- chronofix::chronofix_mcmc_control(
    n_steps = 6000, burnin = 2000, thinning_factor = 8, date_buffer = 15,
    n_chains = chains, parallel = TRUE, n_workers = chains
  )
  hyper <- chronofix::chronofix_hyperparameters(
    gamma_shape_prior_shape = 1, gamma_shape_prior_rate = 0.1,
    gamma_mean_prior_shape = 2, gamma_mean_prior_scale = 10
  )
  set.seed(1)
  started <- Sys.time()
  fit <- chronofix::chronofix_mcmc(cf_data, delay_map, hyper,
    control = control
  )
  seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  # Keep only what the comparisons use, so the summary is small: all draws
  # of the parameters the article reports, each recorded date's probability
  # of being wrong and the imputed onsets of cases with no onset date.
  pars <- fit$pars[
    grepl("^delay[0-9]+_(mean|shape)$|^prob_error$", rownames(fit$pars)),
  ]
  # Draws of both chains, one after the other.
  ess <- as_tibble(t(pars)) |>
    select(starts_with("delay")) |>
    map_dbl(\(x) posterior::ess_bulk(matrix(x, ncol = chains)))
  p_error <- rowMeans(fit$augmented_data$error_indicators, dims = 2) |>
    as_tibble(rownames = "id") |>
    pivot_longer(-id, names_to = "event", values_to = "p_error_cf")
  # Draws of each imputed onset, as days since 1970-01-01.
  onset_draws <- fit$augmented_data$estimated_dates[, "onset", ] |>
    as_tibble(rownames = "row_id", .name_repair = "unique_quiet") |>
    pivot_longer(-row_id, names_to = ".draw", values_to = "onset") |>
    mutate(
      row_id = as.integer(row_id), .draw = match(.draw, unique(.draw)),
      onset = as.numeric(onset)
    ) |>
    semi_join(filter(cases, is.na(onset)), by = "row_id")
  out <- structure(
    list(
      pars = pars, ess = ess, delay_map = fit$delay_map,
      p_error = p_error, onset_draws = onset_draws
    ),
    class = "chronofix_summary", seconds = seconds
  )
  return(out)
}
```

Click to expand for code to fit epidisttree

Code

``` r

fit_epidisttree <- function(cases, ...) {
  model_data <- as_epidist_tree_model(
    cases, delays,
    pathway = "pathway", obs_date = Inf, id = "row_id",
    ...
  )
  fit <- epidist(
    model_data,
    formula = formula, family = Gamma(link = "log"), prior = prior,
    backend = "cmdstanr", chains = 2, cores = 2, iter = 1000, seed = 1,
    refresh = 0, silent = 2
  )
  attr(fit, "data") <- model_data
  # Wall time of sampling, with the chains in parallel.
  attr(fit, "seconds") <- max(rowSums(rstan::get_elapsed_time(fit$fit)))
  return(fit)
}
```

Code

``` r

fits <- list(
  "epidisttree, defaults" = fit_epidisttree(cases),
  "epidisttree, chronofix settings" = fit_epidisttree(
    cases,
    primary = "uniform",
    date_min = min(first_recorded(cases), na.rm = TRUE) - 15
  ),
  chronofix = fit_chronofix(cases)
)
```

## 4 Delay estimates

This section compares the delay estimates of the three fits, then the
probability that a recorded date is wrong.

Click to expand for code to plot the delays

Code

``` r

p_delays <- draws |>
  pivot_longer(
    c(mean, sd),
    names_to = "summary", values_to = "value"
  ) |>
  mutate(summary = if_else(summary == "mean", "Mean", "Standard deviation")) |>
  ggplot(aes(x = value, y = label(pathway), colour = model)) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(vars(label(delay), summary), ncol = 2, scales = "free") +
  scale_y_discrete(limits = rev) +
  labs(x = "Delay (days)", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_delays
```

![Posterior median and 66% and 95% credible intervals of the mean and
standard deviation of each delay, by pathway and fit. Each panel has its
own axis.](figures/ebola-delay-plot-1.png)

Figure 4.1: Posterior median and 66% and 95% credible intervals of the
mean and standard deviation of each delay, by pathway and fit. Each
panel has its own axis.

The fits differ most for onset to outcome report in community deaths
(Figure [4.1](#fig:delay-plot)). Its mean is 23 (90% interval 12 to 38)
days with `epidisttree` defaults, 21 (90% interval 10 to 35) with
`epidisttree` with the settings of `chronofix` and 16 (90% interval 9.6
to 27) with `chronofix` (Table [1.1](#tab:summary-table)). The 90%
intervals of all three overlap, so the line list does not separate these
estimates. The posterior median probability that a recorded date is
wrong is 0.019 (90% interval 0.014 to 0.026), 0.02 (90% interval 0.015
to 0.028) and 0.014 (90% interval 0.0086 to 0.02) in the same order.

## 5 Flagged errors and imputed onsets

This section compares which recorded dates each fit flags as wrong, then
the onsets each fit imputes for cases with no onset date.

Click to expand for code to plot the flagged dates

Code

``` r

cf_error <- fits$chronofix$p_error
flags <- map(fits[1:2], \(f) {
  out <- epidisttree_dates(f, attr(f, "data"), ndraws = 200) |>
    filter(!is.na(recorded)) |>
    mutate(id = as.character(id)) |>
    left_join(cf_error, by = c("id", "event")) |>
    select(event, p_error, p_error_cf)
  return(out)
}) |>
  bind_rows(.id = "model")
p_flags <- ggplot(flags, aes(x = p_error_cf, y = p_error, colour = model)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.4) +
  facet_wrap(~ label(event), nrow = 1) +
  coord_equal() +
  labs(x = "P(error), chronofix", y = "P(error), epidisttree", colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_flags
```

![Probability that each recorded date is wrong in each epidisttree fit
against chronofix, by event. The dashed line marks equal
probabilities.](figures/ebola-flags-plot-1.png)

Figure 5.1: Probability that each recorded date is wrong in each
epidisttree fit against chronofix, by event. The dashed line marks equal
probabilities.

Figure [5.1](#fig:flags-plot) plots each recorded date’s probability of
being wrong in each `epidisttree` fit against `chronofix`. At a
probability of at least 0.5, `epidisttree` defaults flags 26,
`epidisttree` with the settings of `chronofix` 31 and `chronofix` 17 of
1643 recorded dates. At that threshold both `epidisttree` fits agree
with `chronofix` on at least 99% of recorded dates.

Click to expand for code to plot the imputed onsets

Code

``` r

no_onset <- cases |>
  mutate(first = first_recorded(cases, events[-1])) |>
  filter(is.na(onset)) |>
  select(row_id, first)
# Draws of each imputed onset, as days since 1970-01-01.
cf_draws <- semi_join(fits$chronofix$onset_draws, no_onset, by = "row_id")
onset_draws <- c(
  list(chronofix = cf_draws),
  map(fits[1:2], \(f) {
    out <- epidisttree_date_draws(f, attr(f, "data"), ndraws = 200) |>
      filter(event == "onset", is.na(recorded)) |>
      transmute(row_id = as.integer(id), .draw, onset = as.numeric(date))
    return(out)
  })
)
imputed <- onset_draws |>
  map(\(d) summarise(d, onset = mean(onset), .by = row_id)) |>
  bind_rows(.id = "model") |>
  inner_join(no_onset, by = "row_id") |>
  mutate(
    onset = onset - as.numeric(first), model = factor(model, names(fits))
  )
p_onset <- ggplot(imputed, aes(x = first, y = -onset, colour = model)) +
  geom_point() +
  labs(
    x = "First recorded date", y = "Days from imputed onset",
    colour = NULL
  ) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_onset
```

![Days from the imputed onset to the first recorded date for each case
with no onset date, against that first date. Each point is the posterior
mean over draws.](figures/ebola-onset-plot-1.png)

Figure 5.2: Days from the imputed onset to the first recorded date for
each case with no onset date, against that first date. Each point is the
posterior mean over draws.

The fits impute onsets differently over the epidemic (Figure
[5.2](#fig:onset-plot)). The default curve follows the rise and fall of
cases, so it moves onsets for cases recorded when incidence changes
fast, while the flat prior of the other two fits treats every day alike.
On average the imputed onsets fall 3.2 to 3.9 days before the first
recorded date. The flat prior assumes onsets are as likely on every day,
while the root curve follows the rise and fall of the epidemic. The
[growth-rate
article](https://epidisttree.epinowcast.org/articles/growth-rates.md)
shows on simulated data how a flat prior, as in `chronofix`, biases
imputed onsets while incidence grows or falls. For the limits of the
root curve, see the [model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root-limitations).

## 6 Speed

This section compares how fast each fit samples, and how that changes
with the size of the line list. We measure speed as the smallest bulk
effective sample size (ESS) of the delay parameters, divided by the wall
time of sampling with two chains in parallel, warm-up included. We fit
all three to 250, 500, 1000, 2000, and 5000 of the 7439 cases, and both
`epidisttree` fits to all 7439 cases (Figure [6.1](#fig:scaling-plot)).
We do not fit `chronofix` to the full line list, as it would take hours.

Click to expand for code to fit each size

Code

``` r

# The main fits use 500 cases, so the other sizes are fitted here.
scaling <- map(setdiff(sizes, nrow(cases)), \(n) {
  sampled <- sample_cases(n)
  fits <- list(
    "epidisttree, defaults" = fit_epidisttree(sampled),
    "epidisttree, chronofix settings" = fit_epidisttree(
      sampled,
      primary = "uniform",
      date_min = min(first_recorded(sampled), na.rm = TRUE) - 15
    ),
    chronofix = fit_chronofix(sampled)
  )
  return(list(n = nrow(sampled), fits = fits))
})
# The full line list, with epidisttree only.
full <- list(
  n = nrow(ebola),
  fits = list(
    "epidisttree, defaults" = fit_epidisttree(ebola),
    "epidisttree, chronofix settings" = fit_epidisttree(
      ebola,
      primary = "uniform",
      date_min = min(first_recorded(ebola), na.rm = TRUE) - 15
    )
  )
)
scaling <- c(scaling, list(full))
```

Click to expand for code to measure speed and plot it

Code

``` r

ess_per_second <- function(fit) {
  if (inherits(fit, "chronofix_summary")) {
    ess <- fit$ess
  } else {
    ess <- fit |>
      as_draws_df() |>
      subset_draws("^b_(mu|shape)", regex = TRUE) |>
      summarise_draws("ess_bulk") |>
      pull(ess_bulk)
  }
  return(min(ess) / attr(fit, "seconds"))
}
speed <- c(list(list(n = nrow(cases), fits = fits)), scaling) |>
  map(\(s) {
    return(tibble(
      model = names(s$fits), n = s$n,
      seconds = map_dbl(s$fits, attr, "seconds"),
      ess_per_s = map_dbl(s$fits, ess_per_second)
    ))
  }) |>
  bind_rows()
speed_long <- speed |>
  pivot_longer(
    c(seconds, ess_per_s),
    names_to = "what", values_to = "value"
  ) |>
  mutate(
    what = if_else(
      what == "seconds", "Run time (seconds)", "Minimum bulk ESS per second"
    ),
    model = factor(model, names(fits))
  )
p_speed <- ggplot(speed_long, aes(x = n, y = value, colour = model)) +
  geom_vline(xintercept = nrow(ebola), linetype = "dashed", colour = "grey50") +
  geom_line() +
  geom_point() +
  scale_x_log10() +
  scale_y_log10() +
  facet_wrap(~what, scales = "free_y") +
  labs(x = "Cases in the line list", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_speed
```

![Run time and smallest bulk ESS per second of the delay parameters of
each fit, by the number of cases. The dashed line marks the full line
list, which only the epidisttree fits use, so chronofix has no point
there. Both axes are on the log
scale.](figures/ebola-scaling-plot-1.png)

Figure 6.1: Run time and smallest bulk ESS per second of the delay
parameters of each fit, by the number of cases. The dashed line marks
the full line list, which only the epidisttree fits use, so chronofix
has no point there. Both axes are on the log scale.

Figure [6.1](#fig:scaling-plot) shows run time and ESS per second at
each size. Across the 5 sizes, `epidisttree` with the settings of
`chronofix` gave 16 to 99 times the ESS per second of `chronofix`, and
`epidisttree` defaults 6 to 13 times. On the full line list of 7439
cases `epidisttree` defaults took 1867 seconds at 0.41 ESS per second,
and `epidisttree` with the settings of `chronofix` took 287 seconds at
4.4 ESS per second. From 250 to 7439 cases the run time changed by a
factor of 16 for `epidisttree` defaults and 7.6 for `epidisttree` with
the settings of `chronofix`, and from 250 to 5000 cases by 14.6 for
`chronofix`. `chronofix` updates every case’s dates at each step, so its
cost grows with the number of cases. `epidisttree` sums over the dates
of each unique pattern of recorded dates and calendar position, and the
number of these also grows with the number of cases. Almost every case
is its own row: 250, 498, 993, 1970, 4818, and 7043 rows for 250, 500,
1000, 2000, 5000, and 7439 cases. In the full line list these rows share
929 patterns of recorded dates, but a pattern and its first recorded
date together are nearly unique. The flat prior used with the settings
of `chronofix` factorises across calendar position, as does the
exponential-growth prior, so each row’s root sum is one lookup in a sum
shared by its pattern. The root curve of the defaults does not
factorise, so each row sums over its own window. So with the defaults
each extra row adds a sum over its window, and with the flat prior only
a lookup. Summing out the dates and the compiled No-U-Turn sampler of
Stan both contribute to the gain. A root curve with a larger `k` follows
faster changes but is slower to fit (see the [growth-rate
article](https://epidisttree.epinowcast.org/articles/growth-rates.md)).

## 7 Going further

- The [Ebola covariates
  article](https://epidisttree.epinowcast.org/articles/ebola-covariates.md)
  for onset to hospitalisation over time and by country on this line
  list.
- The `epidist` [Ebola
  vignette](https://epidist.epinowcast.org/articles/ebola.html) for more
  on covariates such as sex and location, and delays that change over
  time.
- [epidisttree and
  chronofix](https://epidisttree.epinowcast.org/articles/chronofix.md)
  for how the two models differ.
- The [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.md) for
  fits to the data available at each date, with right censoring and
  truncation.
- The [growth-rate
  article](https://epidisttree.epinowcast.org/articles/growth-rates.md)
  for a flat prior on onset dates against the default curve.
- The [model
  vignette](https://epidisttree.epinowcast.org/articles/model.md) for
  the likelihood.
- The `epidist` [FAQ](https://epidist.epinowcast.org/articles/faq.html)
  and [approximate inference
  vignette](https://epidist.epinowcast.org/articles/approx-inference.html)
  for fitting questions and faster fits.

## 8 Acknowledgements

The data are from Garske et al. (2017), the WHO Ebola Response Team and
the ministries of health of Guinea, Liberia and Sierra Leone who
collected them. The data selection, model structure and `chronofix`
settings are those of
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis) (MIT
licence) and [chronofix](https://github.com/epic-ic/chronofix) by Ed
Knock and Rebecca Nash.

## 9 References

- Garske T, et al. (2017). Heterogeneities in the case fatality ratio in
  the West African Ebola outbreak 2013-2016. *Philosophical Transactions
  of the Royal Society B* 372: 20160308.
  [doi:10.1098/rstb.2016.0308](https://doi.org/10.1098/rstb.2016.0308).
