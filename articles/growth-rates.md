# Epidemic phase and the root-date prior

## 1 Introduction

When a person’s onset date is missing, `chronodist` imputes it from
their later dates. Where it lands depends on the prior on the root date,
the date of the first event, here the onset. The default prior is a
smooth curve over calendar time, the root curve, set by
`lroot ~ s(root_day, k = 3)` (see the root curve figure in the [model
vignette](https://samabbott.co.uk/chronodist/articles/model.html#root)).
`k` is the number of basis functions, so a larger `k` lets the curve
bend more. A flat prior makes onsets equally likely on every day, and is
also the prior of
[`chronofix`](https://samabbott.co.uk/chronodist/articles/chronofix.html#root).
An exponential growth prior makes onsets grow or decline at one rate,
estimated with the delays.

### 1.1 What are we going to do in this article

1.  Simulate line lists that grow, stay flat, decline, or rise to a peak
    and fall.
2.  Fit them with the models in Table [1.1](#tab:fits).
3.  Compare delays and imputed onsets with the truth, by when people
    were first recorded.
4.  Compare the fitted root curves with the true onsets.
5.  Check how the range of wrong dates changes the estimates.
6.  Compare the cost of each fit.

| Fit                     | Root prior         | Line lists |
|:------------------------|:-------------------|:-----------|
| uniform                 | flat               | all        |
| expgrowth               | exponential growth | all        |
| curve                   | curve, `k = 3`     | all        |
| curve, k = 5            | curve, `k = 5`     | all        |
| curve, k = 15           | curve, `k = 15`    | peaked     |
| chronofix               | flat               | all        |
| curve, default date_min | curve, `k = 3`     | growing    |

Table 1.1: The fits. The first five are `chronodist` fits. All fits but
the last start wrong dates 30 days before the first onset day; the last
uses the `chronodist` default. {.table}

### 1.2 What you will learn

- The default curve imputes onsets close to the truth on average in
  every line list.
- A flat prior, as in `chronofix`, imputes the onsets of people recorded
  early in growth too early.
- An exponential growth prior follows steady growth or decline, but not
  a peak.
- The root prior changes imputed onsets far more than delays.
- The default curve smooths a sharp peak and is uncertain near the
  observation time in decline.
- How to raise `k` when the growth rate changes fast, and what it costs
  in speed.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://samabbott.co.uk/chronodist/articles/chronodist.md) and
the [root date section of the model
vignette](https://samabbott.co.uk/chronodist/articles/model.html#root).
For a fit to real data, see the [Ebola
article](https://samabbott.co.uk/chronodist/articles/ebola.md).

### 1.4 Packages used in this article

We use `chronodist`, `epidist`, `chronofix`
(`remotes::install_github("epic-ic/chronofix")`), CmdStan, `dplyr`,
`tidyr`, `purrr`, `ggplot2` and `tidybayes`.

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

## 2 Simulated line lists

This section sets up the delays and simulates the four line lists. Each
line list holds 400 people reported over 60 days, with onsets from 30
days earlier. Incidence grows or declines by 10% a day, stays flat, or
grows by 10% a day to a peak in the middle of the reporting period and
then declines by 10% a day. Onset to report has a mean of 5 days and
onset to hospitalisation a mean of 8. 70% of onsets are missing, so most
onsets are imputed. 5% of recorded dates are wrong.

Code

``` r

delays <- chronodist_delays(
  c("onset", "onset"), c("report", "hosp"),
  name = c("report", "hosp")
)
```

Click to expand for code to simulate the line lists

Code

``` r

truth <- c(
  "onset to report" = 5, "onset to hosp" = 8, "missing onset" = 0.7,
  error = 0.05
)
start <- as.Date("2025-01-01")
date_min <- start - 30
end <- start + 59
peak <- start + 29
# Every event has happened by then, so nothing is truncated.
obs_time <- end + 30
# Daily growth rate before and after the peak.
growth <- list(
  growing = c(0.1, 0.1), flat = c(0, 0), declining = c(-0.1, -0.1),
  peaked = c(0.1, -0.1)
)
```

Code

``` r

simulate_phase <- function(r, seed) {
  set.seed(seed)
  # Split onsets between the two sides of the peak by their incidence.
  n_before <- as.numeric(peak - date_min) + 1
  n_after <- as.numeric(end - peak)
  mass <- c(
    sum(exp(r[1] * (seq_len(n_before) - 1))),
    exp(r[1] * (n_before - 1)) * sum(exp(r[2] * seq_len(n_after)))
  )
  n <- round(6000 * mass / sum(mass))
  sides <- pmap(
    list(n, c(date_min, peak + 1), c(peak, end), r),
    \(n, from, to, rate) {
      return(simulate_chronodist(
        n, delays,
        mean = truth[1:2], sd = c(3, 4), family = Gamma(link = "log"),
        start = from, end = to,
        pgrowth = rate,
        pmiss = c(onset = 0.7, report = 0.1, hosp = 0.2),
        perror = 0.05, obs_time = obs_time, date_min = date_min,
        max_delay = 30
      ))
    }
  )
  true <- bind_rows(map(sides, "true"))
  # Select people by report date, as a line list of reported cases is.
  reported <- true |>
    mutate(.row = row_number()) |>
    filter(report >= start, report <= end) |>
    pull(.row)
  rows <- sort(sample(reported, 400))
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
sims <- map2(growth, seq_along(growth), simulate_phase)
```

Each line list keeps people reported in the 60 days, as a line list of
reported cases does. This cuts off long delays at the end of a growing
epidemic and at the start of a declining one. None of the fits model
this selection, so all of them share its bias in the delays. Each person
is labelled by when their first date was recorded, to look at the start,
the peak and the end. Every event has happened by the observation time,
so nothing is right truncated. These are retrospective line lists, and
the fits are not set up for real-time use (see the [real-time
article](https://samabbott.co.uk/chronodist/articles/real-time.md)).

## 3 Fits

This section defines functions to fit and summarise each model in Table
[1.1](#tab:fits), then fits them. We fit `chronodist` with each root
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
  delay_means <- chronodist_delay_draws(fit) |>
    filter(delay %in% names(truth)) |>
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
    obs_time = obs_time, date_min = dmin, primary = primary, id = "id"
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
from the recorded delays. Across the line lists it is 25 to 30 days for
onset to report and 33 to 77 days for onset to hospitalisation.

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
    earliest_possible_date = date_min, latest_possible_date = obs_time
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

To let the curve change faster, give `lroot` its own formula with a
larger `k`. We do this for the line list with a peak, where the growth
rate turns from 10% to -10% a day.

Code

``` r

wiggly <- brms::bf(mu ~ 1, lroot ~ s(root_day, k = 15))
fit_curve_k <- list(
  peaked = fit_chronodist(sims$peaked, "curve", formula = wiggly)
)
```

We also fit every line list with `k = 5`, a curve that can bend more.

Code

``` r

bendy <- brms::bf(mu ~ 1, lroot ~ s(root_day, k = 5))
fit_curve_k5 <- map(
  sims, fit_chronodist,
  primary = "curve", formula = bendy
)
```

Code

``` r

fit_cf <- map(sims, fit_chronofix)
```

Click to expand for code to combine the fits

Code

``` r

models <- c(
  "uniform", "expgrowth", "curve", "curve, k = 5", "curve, k = 15",
  "chronofix"
)
by_model <- list(
  fit_uniform, fit_expgrowth, fit_curve, fit_curve_k5, fit_curve_k, fit_cf
) |>
  set_names(models)
# Stack one part of every fit, labelled by phase and model.
collect <- function(part) {
  out <- by_model |>
    map(\(fits) bind_rows(map(fits, part), .id = "phase")) |>
    bind_rows(.id = "model") |>
    mutate(
      phase = factor(phase, names(growth)), model = factor(model, models)
    )
  return(out)
}
```

## 4 Delays and missingness

This section compares the mean delays, the probability that an onset is
missing and the error probability with the truth.

Click to expand for code to plot the estimates

Code

``` r

est <- collect("estimates") |>
  mutate(quantity = factor(quantity, names(truth)))
p_estimates <- ggplot(est, aes(x = value, y = phase, colour = model)) +
  geom_vline(
    data = tibble(
      quantity = factor(names(truth), names(truth)), value = unname(truth)
    ),
    aes(xintercept = value), linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~quantity, scales = "free_x") +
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
probability, by line list and fit. The dashed lines are the true
values.](figures/growth-rates-estimates-plot-1.png)

Figure 4.1: Posterior median and 66% and 95% credible intervals of each
mean delay, the probability that an onset is missing and the error
probability, by line list and fit. The dashed lines are the true values.

`chronofix` does not estimate the missingness probability. All the
models give similar delays, missingness and error probabilities (Figure
[4.1](#fig:estimates-plot)). The mean onset to report delay is short in
growth and long in decline for all of them, for example 4.4 (90%
interval 4.1 to 4.8) and 6.2 (90% interval 5.7 to 6.7) days with the
default curve, against a truth of 5. This comes from selecting people by
report date, not from the root prior. With exponential growth it is 4.4
(90% interval 4 to 4.8) and 6.9 (90% interval 6.4 to 7.5) days, and with
a flat prior 4.4 (90% interval 4.1 to 4.8) and 6.5 (90% interval 6 to 7)
days.

## 5 Imputed onsets

This section compares the imputed onsets of people with no recorded
onset with their true onsets, first over everyone and then by when
people were first recorded.

Click to expand for code to plot the imputed onsets

Code

``` r

onset <- collect("onset") |>
  mutate(window = factor(window, windows))
p_onset <- ggplot(onset, aes(x = error, y = phase, colour = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~window) +
  scale_y_discrete(limits = rev) +
  labs(x = "Error of imputed onsets (days)", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_onset
```

![Average error of the imputed onsets in each posterior draw, in days,
by line list and fit. A negative error means the imputed onset is too
early. Panels split people by when their first date was
recorded.](figures/growth-rates-onset-plot-1.png)

Figure 5.1: Average error of the imputed onsets in each posterior draw,
in days, by line list and fit. A negative error means the imputed onset
is too early. Panels split people by when their first date was recorded.

Figure [5.1](#fig:onset-plot) shows the average error of the imputed
onsets for each fit. Over everyone, the default curve puts imputed
onsets -0.3 (-0.8 to 0.1) days from the truth in growth, -0.3 (-0.9 to
0.3) when flat and -0.2 (-0.8 to 0.4) in decline, with 90% intervals.
With a flat prior `chronodist` gives -1.2 (-2 to -0.3) days in growth,
-0.3 (-1.2 to 0.6) when flat and 0.7 (-0.2 to 1.6) in decline.
`chronofix` gives -0.7 (-1.5 to 0.1) days in growth, 0.2 (-0.7 to 1)
when flat and 1.2 (0.4 to 2) in decline. Both flat priors put imputed
onsets too early in growth and too late in decline. With exponential
growth `chronodist` gives -0.4 (-1.1 to 0.3) days in growth, -0.5 (-1.4
to 0.4) when flat and -0.8 (-1.6 to 0) in decline.

The bias is largest for people first recorded early in a growing line
list. Their onsets are imputed 16.1 (3.6 to 30.1) days too early with a
flat prior, 15.4 (2.8 to 29.8) with `chronofix`. The default curve is
1.1 (-1.8 to 6) days out, the curve with `k = 5` 0.4 (-2.3 to 2.6) days
and exponential growth -8.2 (-19.8 to 1.8) days. Only 2 people were
first recorded in the last two weeks of the declining line list, so the
numbers there are noisy. For them a flat prior imputes onsets 26.1 (21
to 30.5) days too late and `chronofix` 26.3 (20.2 to 31.2) days too
late. The default curve gives -13.8 (-30.5 to 7) days, too early on
average and very uncertain. With so few onsets near the observation
time, the curve there leans on its trend. With the peak, the default
curve is -0.5 (-1 to 0.1) days out over everyone and -0.2 (-0.8 to 0.4)
days out for people first recorded near the peak. One growth rate cannot
follow a peak, and exponential growth is -0.8 (-1.8 to 0) days out over
everyone and 0 (-1 to 1) days out near the peak.

## 6 The fitted root curve

This section compares the fitted root curves with the share of true
onsets on each day.

Click to expand for code to plot the root curves

Code

``` r

root <- collect("curve")
days <- seq(date_min, obs_time, by = "day")
onsets <- map(sims, "people") |>
  bind_rows(.id = "phase") |>
  select(phase, date = onset) |>
  filter(date >= date_min, date <= obs_time) |>
  count(phase, date) |>
  complete(phase, date = days, fill = list(n = 0)) |>
  mutate(share = n / 400, phase = factor(phase, names(growth)))
p_curve <- ggplot(onsets, aes(x = date)) +
  geom_col(aes(y = share), fill = "grey80", width = 1) +
  geom_ribbon(
    data = root, aes(ymin = lower, ymax = upper, fill = model),
    alpha = 0.3
  ) +
  geom_line(data = root, aes(y = median, colour = model)) +
  facet_wrap(~phase, nrow = 1) +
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

Figure [6.1](#fig:curve-plot) shows that the default curve follows
growth, decline and a flat epidemic, and smooths the peak. In the week
around the peak it holds 21% (90% interval 20% to 22%) of onsets,
against 32% of the true onsets. With `k = 15` it holds 27% (90% interval
25% to 29%). Raising `k` moved the imputed onsets little here, -0.5 (-1
to 0.1) days against -0.5 (-1 to 0.1) over everyone. For the limits of
the root curve, see the [model
vignette](https://samabbott.co.uk/chronodist/articles/model.html#root-limitations).

## 7 The range of wrong dates

This section refits one line list with the default range of wrong dates.

`date_min` is the first day a wrong date can fall on and the first day
of the root window (see the [model
vignette](https://samabbott.co.uk/chronodist/articles/model.html#errors)).
The fits above start it 30 days before the first onset day, on
2024-12-02. The default is set from the `max_delay` of each delay (see
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)),
here 2024-10-25. We refit the growing line list with the default curve
and the default `date_min`.

Code

``` r

fit_dmin <- fit_chronodist(sims$growing, "curve", dmin = NULL)
```

With the default `date_min` the mean onset to report delay is 4.5 (90%
interval 4.1 to 4.9) days, against 4.4 (90% interval 4.1 to 4.8) with
`date_min` 30 days before the first onset day. The mean onset to
hospitalisation delay is 8.2 (90% interval 7.7 to 8.7) days, against 8.1
(90% interval 7.7 to 8.7). The error probability is 0.044 (90% interval
0.032 to 0.06), against 0.049 (90% interval 0.036 to 0.064). Imputed
onsets are -0.4 (-0.9 to 0) days from the truth over everyone, against
-0.3 (-0.8 to 0.1). The default range changes the estimates little here.

## 8 Computation

Times are the wall time of sampling with two chains in parallel. On
average a `chronodist` fit took 31 seconds with the default curve, 20
with a flat prior and 82 with growth. The curve with `k = 5` took 91
seconds and with `k = 15` 84 seconds. The smallest bulk ESS of the `b_`
coefficients per second, averaged over line lists, was 70 with the
default curve, 21 with `k = 5` and 130 with a flat prior. The sampler
took 14.5 leapfrog steps per iteration with the default curve, 36.2 with
`k = 5` and 7.3 with a flat prior. A curve also costs more per step than
a flat prior, as each root day has its own weight. The faster default
costs some accuracy near the peak, where its imputed onsets were -0.2
(-0.8 to 0.4) days out against -0.2 (-0.7 to 0.4) with `k = 5`. Raise
`k` when following changes in the growth rate matters more than speed. A
`chronofix` fit took 18 minutes. Across all fits the largest R-hat of
the main parameters (the `b_` coefficients in `chronodist`, the delay
means and error probability in `chronofix`) was 1.009 and the smallest
bulk effective sample size was 1150. The `chronodist` fits had 0
divergent transitions.
