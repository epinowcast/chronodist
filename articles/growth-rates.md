# Epidemic phase and the root-date prior

## 1 Introduction

This article is for users who want to know when the prior on onset dates
matters, and which prior to use. For a first fit, see the [getting
started
article](https://chronodist.epinowcast.org/articles/chronodist.md)
instead.

When a person’s onset date is missing, `chronodist` imputes it from
their later dates. Where it lands depends on the prior on the *root
date*, the date of the first event, here the onset. The default prior is
the *root curve*, a smooth curve over calendar time set by
`lroot ~ s(root_day, k = 3)`. The root curve figure in the [model
vignette](https://chronodist.epinowcast.org/articles/model.html#root)
shows it. `k` is the number of basis functions, so a larger `k` lets the
curve bend more. A flat prior makes onsets equally likely on every day.
It is also the prior of
[`chronofix`](https://chronodist.epinowcast.org/articles/chronofix.html#root).
An exponential growth prior makes onsets grow or decline at one rate,
estimated with the delays.

A person’s onset can fall anywhere in the spread of the delays before
their recorded dates. When incidence grows, later days in that spread
hold more onsets than earlier ones. A flat prior ignores this. So how
much the root prior matters depends on the growth rate and on the length
and spread of the delays.

### 1.1 What are we going to do in this article

1.  Simulate line lists that grow or decline by 3% or 5% a day, stay
    flat, or rise to a peak and fall, with short or long delays (Table
    [1.1](#tab:scenarios)).
2.  Fit them with the models in Table [1.2](#tab:fits).
3.  Compare imputed onsets with the truth, by growth rate and delay
    length, and by when people were first recorded.
4.  Compare delays with the truth.
5.  Compare the fitted root curves with the true onsets.
6.  Check how the range of wrong dates changes the estimates.
7.  Compare the cost of each fit.

| Line list | Daily growth rate | Doubling or halving time (days) | Delays |
|:---|:---|:---|:---|
| flat | 0 |  | short and long |
| growing 3% | 0.03 | 23 | short and long |
| growing 5% | 0.05 | 14 | short and long |
| declining 5% | -0.05 | 14 | short and long |
| peaked | 0.05 to the peak, then -0.05 | 14 | short |

Table 1.1: The simulated line lists. Short delays have means of 5 days
from onset to report and 8 to hospitalisation. Long delays have means of
15 and 20 days with a wider spread. The flat and peaked line lists have
short delays only. {.table}

| Fit | Root prior | Line lists |
|:---|:---|:---|
| curve | curve, `k = 3` (the default) | all |
| uniform | flat | all |
| expgrowth | exponential growth | all |
| curve, k = 5 | curve, `k = 5` | peaked |
| curve, k = 15 | curve, `k = 15` | peaked |
| chronofix | flat | all |
| curve, default date_min | curve, `k = 3` | growing 5%, short delays |

Table 1.2: The fits. All fits but `chronofix` use `chronodist`. All fits
but the last start wrong dates 60 days before the first reporting day;
the last uses the `chronodist` default. {.table}

### 1.2 What you will learn

- A flat prior, as in `chronofix`, imputes onsets too early for people
  first recorded early in growth, and too late for people first recorded
  late in a decline.
- This bias grows with the growth rate.
- Long delays make it larger at 3% growth and at the end of a decline.
- Over everyone a flat prior is close to the truth, except in a decline
  with long delays, because errors at the two ends of a line list
  cancel.
- The default curve imputes onsets close to the truth with short delays.
  With long delays it is a few days late in a decline and for people
  first recorded early in growth.
- Exponential growth follows steady growth, but puts onsets too early in
  a decline with long delays.
- The root prior moves the delays little, except in a decline with long
  delays.
- The default curve smooths a sharp peak, and a larger `k` follows it
  more closely at a cost in speed.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://chronodist.epinowcast.org/articles/chronodist.md) and
the [root date section of the model
vignette](https://chronodist.epinowcast.org/articles/model.html#root).
For a fit to real data, see the [Ebola
article](https://chronodist.epinowcast.org/articles/ebola.md).

### 1.4 Packages used in this article

We use `chronodist`, `epidist`, `chronofix`, CmdStan, `dplyr`, `tidyr`,
`purrr`, `ggplot2` and `tidybayes`. Install `chronofix` with
`remotes::install_github("epic-ic/chronofix")`.

Code

``` r

library(chronodist)
library(epidist)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tidybayes)
```

These packages simulate, fit and plot every line list below.

## 2 Simulated line lists

This section sets up the delays and simulates the eight line lists in
Table [1.1](#tab:scenarios). Each line list holds 400 people reported
over 60 days, with onsets from 60 days earlier. Incidence grows or
declines by 3% or 5% a day, stays flat, or grows by 5% a day to a peak
in the middle of the reporting period and then declines by 5% a day. A
growth rate of 3% a day doubles incidence in about 23 days, and 5% in
about 14. Short delays have a mean of 5 days from onset to report and 8
from onset to hospitalisation, with standard deviations of 3 and 4 days.
Long delays have means of 15 and 20 days, with standard deviations of 10
and 12 days. 70% of onsets are missing, so most onsets are imputed. 5%
of recorded dates are wrong.

Code

``` r

delays <- chronodist_delays(
  c("onset", "onset"), c("report", "hosp"),
  name = c("report", "hosp")
)
```

Every line list has these two delays from onset, with short or long
means.

Click to expand for code to simulate the line lists

Code

``` r

quantities <- c("onset to report", "onset to hosp", "missing onset", "error")
delay_sets <- list(
  short = list(mean = c(5, 8), sd = c(3, 4)),
  long = list(mean = c(15, 20), sd = c(10, 12))
)
# The true value of each quantity with each set of delays.
truth <- delay_sets |>
  imap(\(d, set) {
    return(tibble(
      delays = set, quantity = quantities, value = c(d$mean, 0.7, 0.05)
    ))
  }) |>
  bind_rows()
n_people <- 400
start <- as.Date("2025-01-01")
date_min <- start - 60
end <- start + 59
peak <- start + 29
# Every event has happened by then, so nothing is censored.
obs_date <- end + 90
# Each line list: its daily growth rate before and after the peak, and its
# delays.
scenarios <- tribble(
  ~growth, ~delays, ~before, ~after,
  "flat", "short", 0, 0,
  "growing 3%", "short", 0.03, 0.03,
  "growing 5%", "short", 0.05, 0.05,
  "declining 5%", "short", -0.05, -0.05,
  "peaked", "short", 0.05, -0.05,
  "growing 3%", "long", 0.03, 0.03,
  "growing 5%", "long", 0.05, 0.05,
  "declining 5%", "long", -0.05, -0.05
) |>
  mutate(line_list = paste0(growth, ", ", delays, " delays"))
growth_levels <- unique(scenarios$growth)
```

Code

``` r

simulate_line_list <- function(before, after, delays_set, seed) {
  set.seed(seed)
  r <- c(before, after)
  d <- delay_sets[[delays_set]]
  # Split onsets between the two sides of the peak by their incidence.
  n_before <- as.numeric(peak - date_min) + 1
  n_after <- as.numeric(end - peak)
  mass <- c(
    sum(exp(r[1] * (seq_len(n_before) - 1))),
    exp(r[1] * (n_before - 1)) * sum(exp(r[2] * seq_len(n_after)))
  )
  n <- round(20000 * mass / sum(mass))
  sides <- pmap(
    list(n, c(date_min, peak + 1), c(peak, end), r),
    \(n, from, to, rate) {
      return(simulate_chronodist(
        n, delays,
        mean = d$mean, sd = d$sd, family = Gamma(link = "log"),
        start = from, end = to,
        pgrowth = rate,
        pmiss = c(onset = 0.7, report = 0.1, hosp = 0.2),
        perror = 0.05, obs_date = obs_date, date_min = date_min,
        max_delay = Inf
      ))
    }
  )
  true <- bind_rows(map(sides, "true"))
  # Select people by report date, as a line list of reported cases is.
  reported <- true |>
    mutate(.row = row_number()) |>
    filter(report >= start, report <= end) |>
    pull(.row)
  rows <- sort(sample(reported, n_people))
  observed <- bind_rows(map(sides, "observed")) |>
    slice(rows) |>
    mutate(id = row_number())
  # Where each person's first recorded date falls in the reporting period.
  when <- observed |>
    transmute(
      id,
      first = pmin(onset, report, hosp, na.rm = TRUE),
      when = case_when(
        first < start + 14 ~ "first two weeks",
        abs(first - peak) <= 7 ~ "middle two weeks",
        first > end - 14 ~ "last two weeks",
        .default = "other"
      )
    ) |>
    select(id, when)
  # Each person's true onset and when they were first recorded.
  people <- true |>
    slice(rows) |>
    transmute(id = row_number(), onset) |>
    left_join(when, by = "id")
  return(list(observed = observed, people = people))
}
sims <- pmap(
  list(
    scenarios$before, scenarios$after, scenarios$delays,
    seq_len(nrow(scenarios))
  ),
  simulate_line_list
) |>
  set_names(scenarios$line_list)
```

Each line list keeps people reported in the 60 days, as a line list of
reported cases does. This cuts off long delays at the end of a growing
epidemic and at the start of a declining one. None of the fits model
this selection, so all of them share its bias in the delays. Each person
is labelled by when their first date was recorded, to look at the start,
the peak and the end. Every event has happened by the observation time,
so nothing is right censored or truncated. Each line list is one
simulated dataset, so the intervals below are posterior intervals for
that dataset, not spread across repeated simulations. These are
retrospective line lists, and the fits are not set up for real-time use.
For real-time use, see the [real-time
article](https://chronodist.epinowcast.org/articles/real-time.md).

## 3 Fits

This section defines functions to fit and summarise each model in Table
[1.2](#tab:fits), then fits them. We fit `chronodist` with each root
prior: the default curve (`"curve"`), flat (`"uniform"`) and exponential
growth (`"expgrowth"`). We fit `chronofix` with the same delay families
and the same range of dates. Each fit runs two chains in parallel.

Click to expand for code to summarise each fit

Code

``` r

windows <- c("all", "first two weeks", "middle two weeks", "last two weeks")
# Average error of imputed onsets in each draw, overall and by window, from
# the error of each person's imputed onset in each draw.
onset_error <- function(err) {
  out <- bind_rows(mutate(err, window = "all"), mutate(err, window = when)) |>
    filter(window %in% windows) |>
    summarise(error = mean(error), .by = c(window, .draw))
  return(out)
}

summarise_fit <- function(fit, model_data, sim, primary) {
  delay_means <- chronodist_delay_summary_draws(fit) |>
    filter(delay %in% quantities) |>
    transmute(quantity = delay, value = mean)
  probs <- chronodist_prob_draws(fit) |>
    filter(event == "onset") |>
    transmute(`missing onset` = pmiss, error = perror) |>
    pivot_longer(
      everything(),
      names_to = "quantity", values_to = "value"
    )
  estimates <- bind_rows(delay_means, probs)
  # Error of each imputed onset in each draw.
  err <- chronodist_date_draws(fit, model_data, ndraws = 400) |>
    filter(event == "onset", is.na(recorded)) |>
    left_join(sim$people, by = "id") |>
    mutate(error = as.numeric(date - onset)) |>
    summarise(error = mean(error), .by = c(id, when, .draw))
  root <- NULL
  peak_share <- NULL
  if (primary == "curve") {
    root_draws <- chronodist_root_draws(fit, ndraws = 400)
    # Share of root dates in the week around the peak, in each draw.
    peak_share <- root_draws |>
      filter(abs(date - peak) <= 3) |>
      summarise(share = sum(prior), .by = .draw)
    root <- root_draws |>
      summarise(
        lower = quantile(prior, 0.05),
        median = median(prior),
        upper = quantile(prior, 0.95),
        .by = date
      ) |>
      arrange(date)
  }
  conv <- fit |>
    posterior::as_draws_df() |>
    posterior::subset_draws("^b_", regex = TRUE) |>
    posterior::summarise_draws("rhat", "ess_bulk")
  return(list(
    estimates = estimates,
    onset = onset_error(err),
    curve = root,
    peak_share = peak_share,
    # Wall time of sampling, with the chains in parallel.
    seconds = max(rowSums(rstan::get_elapsed_time(fit$fit))),
    rhat = max(conv$rhat, na.rm = TRUE),
    ess = min(conv$ess_bulk, na.rm = TRUE),
    divergent = epidist_diagnostics(fit)$divergent_transitions,
    # Mean leapfrog steps per iteration after warm-up.
    steps = mean(brms::nuts_params(fit, pars = "n_leapfrog__")$Value)
  ))
}
```

Click to expand for code to fit chronodist

Code

``` r

fit_chronodist <- function(sim, primary, formula = brms::bf(mu ~ 1),
                           dmin = date_min) {
  model_data <- as_epidist_chronodist_model(
    sim$observed, delays,
    obs_date = obs_date, date_min = dmin, primary = primary, id = "id"
  )
  # Events are missing at different rates. Onset takes the shared rate.
  pmiss_events <- brms::lf(pmissreport ~ 1, pmisshosp ~ 1)
  fit <- epidist(
    model_data,
    formula = formula + pmiss_events, family = Gamma(link = "log"),
    backend = "cmdstanr", chains = 2, cores = 2, seed = 1, refresh = 0,
    silent = 2
  )
  return(summarise_fit(fit, model_data, sim, primary))
}
```

The `chronodist` fits use the default `max_delay` of each delay, set
from the recorded delays. With short delays it is 23 to 161 days for
onset to report and 29 to 112 days for onset to hospitalisation. With
long delays it is 65 to 127 and 94 to 112 days. Wrong dates in the
recorded delays widen it, which is why it varies so much between line
lists.

Click to expand for code to fit chronofix

Code

``` r

fit_chronofix <- function(sim) {
  events <- c("onset", "report", "hosp")
  cf_data <- sim$observed |>
    transmute(
      row_id = id, group = "all", across(all_of(events), as.character)
    ) |>
    chronofix::chronofix_prepare_data(id = "row_id")
  steps <- 10000
  control <- chronofix::chronofix_mcmc_control(
    n_steps = steps, burnin = steps / 4, thinning_factor = 10,
    n_chains = 2, parallel = TRUE, n_workers = 2,
    earliest_possible_date = date_min, latest_possible_date = obs_date
  )
  # The gamma priors of chronofix-analysis.
  hyper <- chronofix::chronofix_hyperparameters(
    gamma_shape_prior_shape = 1, gamma_shape_prior_rate = 0.1,
    gamma_mean_prior_shape = 2, gamma_mean_prior_scale = 10
  )
  delay_map <- data.frame(
    from = "onset", to = c("report", "hosp"), group = "all",
    distribution = "gamma", stringsAsFactors = FALSE
  )
  set.seed(1)
  started <- Sys.time()
  samples <- chronofix::chronofix_mcmc(
    cf_data, delay_map, hyper,
    control = control
  )
  seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  # Draws of both chains, one after the other.
  key <- t(samples$pars) |>
    as_tibble() |>
    transmute(
      `onset to report` = delay1_mean, `onset to hosp` = delay2_mean,
      error = prob_error
    )
  conv <- key |>
    mutate(.chain = rep(1:2, each = n() / 2)) |>
    posterior::as_draws_df() |>
    posterior::summarise_draws("rhat", "ess_bulk")
  no_onset <- sim$observed |>
    filter(is.na(onset)) |>
    pull(id)
  # Imputed onsets of people with none recorded, as a people by draws matrix.
  imputed <- samples$augmented_data$estimated_dates[no_onset, "onset", ]
  err <- imputed |>
    as_tibble(.name_repair = \(x) as.character(seq_along(x))) |>
    mutate(id = no_onset) |>
    pivot_longer(
      -id,
      names_to = ".draw", values_to = "imputed",
      names_transform = as.integer
    ) |>
    left_join(sim$people, by = "id") |>
    mutate(error = imputed - as.numeric(onset))
  return(list(
    estimates = pivot_longer(
      key, everything(),
      names_to = "quantity", values_to = "value"
    ),
    onset = onset_error(err),
    seconds = seconds,
    rhat = max(conv$rhat, na.rm = TRUE),
    ess = min(conv$ess_bulk, na.rm = TRUE), divergent = 0
  ))
}
```

Code

``` r

fit_uniform <- map(sims, fit_chronodist, primary = "uniform")
```

Code

``` r

fit_expgrowth <- map(sims, fit_chronodist, primary = "expgrowth")
```

Code

``` r

fit_curve <- map(sims, fit_chronodist, primary = "curve")
```

These three sets of fits differ only in the root prior, so any
difference in imputed onsets between them comes from it.

To let the curve change faster, give `lroot` its own formula with a
larger `k`. We do this for the line list with a peak, where the growth
rate turns from 5% to -5% a day, with `k = 5` and `k = 15`.

Code

``` r

peaked <- "peaked, short delays"
bendy <- brms::bf(mu ~ 1, lroot ~ s(root_day, k = 5))
wiggly <- brms::bf(mu ~ 1, lroot ~ s(root_day, k = 15))
fit_curve_k5 <- list(fit_chronodist(sims[[peaked]], "curve", bendy)) |>
  set_names(peaked)
fit_curve_k <- list(fit_chronodist(sims[[peaked]], "curve", wiggly)) |>
  set_names(peaked)
```

These two fits show what a more flexible curve gains at a peak and what
it costs.

Code

``` r

fit_cf <- map(sims, fit_chronofix)
```

The `chronofix` fits also use a flat prior, so they show its effect
outside `chronodist`.

Click to expand for code to combine the fits

Code

``` r

models <- c(
  "curve", "uniform", "expgrowth", "curve, k = 5", "curve, k = 15",
  "chronofix"
)
by_model <- list(
  fit_curve, fit_uniform, fit_expgrowth, fit_curve_k5, fit_curve_k, fit_cf
) |>
  set_names(models)
# Stack one part of every fit, labelled by line list and model.
collect <- function(part) {
  out <- by_model |>
    map(\(fits) bind_rows(map(fits, part), .id = "line_list")) |>
    bind_rows(.id = "model") |>
    left_join(select(scenarios, line_list, growth, delays), by = "line_list") |>
    mutate(
      growth = factor(growth, growth_levels),
      delays = factor(delays, c("short", "long")),
      model = factor(model, models)
    )
  return(out)
}
```

## 4 Imputed onsets

This section compares the imputed onsets of people with no recorded
onset with their true onsets. It first looks over everyone, by growth
rate and delay length, and then by when people were first recorded.

Click to expand for code to plot the imputed onsets

Code

``` r

onset <- collect("onset") |>
  mutate(window = factor(window, windows))
# The fits on every line list.
main_models <- c("curve", "uniform", "expgrowth", "chronofix")
p_onset <- onset |>
  filter(window == "all", model %in% main_models) |>
  ggplot(aes(x = error, y = growth, colour = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~delays, labeller = label_both) +
  scale_y_discrete(limits = rev) +
  labs(x = "Error of imputed onsets (days)", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
p_onset_when <- onset |>
  filter(window != "all", model %in% main_models) |>
  ggplot(aes(x = error, y = growth, colour = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_grid(delays ~ window,
    labeller = label_both, scales = "free_y",
    space = "free_y"
  ) +
  scale_y_discrete(limits = rev) +
  labs(x = "Error of imputed onsets (days)", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_onset
```

![Average error of the imputed onsets over everyone in each posterior
draw, in days, by line list and fit. A negative error means the imputed
onset is too early. Panels split the line lists by delay
length.](figures/growth-rates-onset-plot-1.png)

Figure 4.1: Average error of the imputed onsets over everyone in each
posterior draw, in days, by line list and fit. A negative error means
the imputed onset is too early. Panels split the line lists by delay
length.

Figure [4.1](#fig:onset-plot) shows the average error of the imputed
onsets over everyone, with 90% intervals. Over everyone the root prior
matters little, because people recorded early and late pull in opposite
directions. With a flat prior `chronodist` is 0.1 (-1.1 to 1.3) days out
at 5% growth with short delays and -1.4 (-3.1 to 0.1) with long delays.
The default curve is 0.1 (-0.4 to 0.5) and -0.2 (-1.2 to 0.7) days out.
The largest errors over everyone are in a decline at 5% with long
delays. There a flat prior is 3 (1 to 5.1) days out in `chronodist` and
3.9 (2 to 6) in `chronofix`. The default curve is 2.7 (1.1 to 4.2) days
out and exponential growth -4 (-6.4 to -1.8).

Code

``` r

p_onset_when
```

![Average error of the imputed onsets in each posterior draw, in days,
by when people were first recorded, line list and fit. A negative error
means the imputed onset is too early. Rows split the line lists by delay
length.](figures/growth-rates-onset-when-plot-1.png)

Figure 4.2: Average error of the imputed onsets in each posterior draw,
in days, by when people were first recorded, line list and fit. A
negative error means the imputed onset is too early. Rows split the line
lists by delay length.

Figure [4.2](#fig:onset-when-plot) splits people by when their first
date was recorded. This is where the root prior matters. For people
first recorded in the first two weeks of growth, a flat prior imputes
onsets too early. With short delays it is 2.9 (-1 to 5.4) days too early
at 3% growth and 13.8 (4.3 to 23.3) at 5%. With long delays it is 5.2
(0.2 to 9.6) and 9.3 (2.5 to 15.4) days too early. `chronofix` is 12.8
(3.4 to 21.5) days too early at 5% with short delays and 8.7 (2.1 to
15.3) with long delays. For people first recorded in the last two weeks
of a decline at 5%, a flat prior imputes onsets 8 (0.8 to 14.5) days too
late with short delays and 23.2 (17.3 to 28.6) with long delays. Only 15
people are in that window with long delays, so its interval is wide. So
the bias grows with the growth rate, and with the delay length at 3%
growth and at the end of a decline. When incidence is flat a flat prior
is -3 (-6.3 to 0.7) days out in the first two weeks, and the interval
includes 0. Its lean to early onsets there comes from selecting people
by report date, which leaves fewer onsets at the start of the line list
than later.

The default curve is -0.3 (-3.7 to 2.2) days out in the first two weeks
of growth at 5% with short delays and 3.2 (-0.5 to 7) with long delays.
In the last two weeks of a decline at 5% with long delays it is 1.1
(-5.4 to 8.4) days out. Near the peak the default curve is 0.4 (-0.2 to
1.1) days out and exponential growth 0.5 (-1 to 2.1) days out.

## 5 Delays and missingness

This section compares the mean delays, the probability that an onset is
missing and the error probability with the truth.

Click to expand for code to plot the estimates

Code

``` r

est <- collect("estimates") |>
  filter(model %in% main_models) |>
  mutate(quantity = factor(quantity, quantities))
truth_lines <- truth |>
  mutate(
    quantity = factor(quantity, quantities),
    delays = factor(delays, c("short", "long"))
  )
p_estimates <- ggplot(est, aes(x = value, y = growth, colour = model)) +
  geom_vline(
    data = truth_lines,
    aes(xintercept = value), linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(delays ~ quantity,
    nrow = 2, scales = "free",
    labeller = labeller(delays = label_both)
  ) +
  scale_y_discrete(limits = rev) +
  labs(x = "Posterior estimate", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_estimates
```

![Posterior median and 66% and 95% credible intervals of each mean
delay, the probability that an onset is missing and the error
probability, by line list and fit. Rows split the line lists by delay
length. The dashed lines are the true
values.](figures/growth-rates-estimates-plot-1.png)

Figure 5.1: Posterior median and 66% and 95% credible intervals of each
mean delay, the probability that an onset is missing and the error
probability, by line list and fit. Rows split the line lists by delay
length. The dashed lines are the true values.

`chronofix` does not estimate the missingness probability. Figure
[5.1](#fig:estimates-plot) shows that the root prior moves the delays
little, except in a decline with long delays. With long delays at 5%
growth, the mean onset to report delay is 11 (90% interval 10 to 12)
days with the default curve and 12 (90% interval 11 to 13) with a flat
prior, against a truth of 15. `chronofix` gives 12 (90% interval 11 to
13) days. The mean delay is short in growth and long in decline for
every fit, for example 11 (90% interval 10 to 12) and 20 (90% interval
19 to 22) days with the default curve. This comes from selecting people
by report date, not from the root prior. In a decline at 5% with long
delays the mean onset to report delay is 20 (90% interval 19 to 22) days
with the default curve, 23 (90% interval 21 to 25) with a flat prior and
27 (90% interval 24 to 29) with exponential growth. `chronofix` gives 21
(90% interval 20 to 23) days.

## 6 The fitted root curve

This section compares the fitted root curves with the share of true
onsets on each day.

Click to expand for code to plot the root curves

Code

``` r

root <- collect("curve")
days <- seq(date_min, obs_date, by = "day")
onsets <- map(sims, "people") |>
  bind_rows(.id = "line_list") |>
  select(line_list, date = onset) |>
  filter(date >= date_min, date <= obs_date) |>
  count(line_list, date) |>
  complete(line_list, date = days, fill = list(n = 0)) |>
  mutate(
    share = n / n_people, line_list = factor(line_list, scenarios$line_list)
  )
root <- mutate(root, line_list = factor(line_list, scenarios$line_list))
p_curve <- ggplot(onsets, aes(x = date)) +
  geom_col(aes(y = share), fill = "grey80", width = 1) +
  geom_ribbon(
    data = root, aes(ymin = lower, ymax = upper, fill = model),
    alpha = 0.3
  ) +
  geom_line(data = root, aes(y = median, colour = model)) +
  facet_wrap(~line_list, ncol = 3) +
  labs(x = NULL, y = "Share of onsets per day", fill = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_curve
```

![Share of true onsets on each day (bars) and the fitted root curves
with 90% credible intervals (lines), by line
list.](figures/growth-rates-curve-plot-1.png)

Figure 6.1: Share of true onsets on each day (bars) and the fitted root
curves with 90% credible intervals (lines), by line list.

Figure [6.1](#fig:curve-plot) shows that the default curve follows the
shape of the true onsets in each line list. These rise and then fall
even in growth, because each line list keeps only people reported in the
60 days. The curve smooths the sharpest changes, such as the end of
growth at 5% a day and the peak. In the week around the peak it holds
15% (90% interval 14% to 16%) of onsets, against 18% of the true onsets.
With `k = 5` it holds 18% (90% interval 16% to 19%) and with `k = 15`
19% (90% interval 18% to 20%). Near the peak the imputed onsets were 0.4
(-0.2 to 1.1) days out with `k = 3` and 0.3 (-0.4 to 1.1) with `k = 15`,
so the more flexible curve did not move them. For the limits of the root
curve, see the [model
vignette](https://chronodist.epinowcast.org/articles/model.html#root-limitations).

## 7 The range of wrong dates

This section refits one line list with the default range of wrong dates.

`date_min` is the first day a wrong date can fall on and the first day
of the root window. The [model
vignette](https://chronodist.epinowcast.org/articles/model.html#errors)
describes it. The fits above start it 60 days before the first reporting
day, on 2024-11-02. The default is set from the `max_delay` of each
delay, here 2024-10-15.
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md)
describes how. We refit the line list growing by 5% a day with short
delays, with the default curve and the default `date_min`.

Code

``` r

fit_dmin <- fit_chronodist(sims[[dmin_list]], "curve", dmin = NULL)
```

This refit differs from the default curve fit above only in `date_min`.

With the default `date_min` the mean onset to report delay is 4.4 (90%
interval 4 to 4.7) days, against 4.4 (90% interval 4 to 4.7) with
`date_min` 60 days before the first reporting day. The mean onset to
hospitalisation delay is 8.5 (90% interval 8 to 9) days, against 8.5
(90% interval 8 to 9). The error probability is 0.039 (90% interval
0.028 to 0.052), against 0.039 (90% interval 0.029 to 0.052). Imputed
onsets are 0.1 (-0.4 to 0.6) days from the truth over everyone, against
0.1 (-0.4 to 0.5).

## 8 Computation

This section compares the time each fit took and how well it sampled.

Times are the wall time of sampling with two chains in parallel. On
average a `chronodist` fit took 100 seconds with the default curve, 62
with a flat prior and 328 with exponential growth. With the default
curve it took 78 seconds with short delays and 135 with long delays, as
the longer `max_delay` adds days to sum over. On the peaked line list
the curve took 29 seconds with the default `k = 3`, 102 with `k = 5` and
142 with `k = 15`. The smallest bulk ESS of the `b_` coefficients per
second, averaged over line lists, was 38 with the default curve and 70
with a flat prior. The sampler took 13.8 leapfrog steps per iteration
with the default curve and 7.2 with a flat prior. Raise `k` when
following changes in the growth rate matters more than speed. A
`chronofix` fit took 19 minutes on average. Across all fits the largest
R-hat of the main parameters (the `b_` coefficients in `chronodist`, the
delay means and error probability in `chronofix`) was 1.01 and the
smallest bulk effective sample size was 1137. The `chronodist` fits had
0 divergent transitions.
