# Real-time delays: adjusting for right censoring and truncation

## 1 Introduction

This article is for users who fit line lists during an outbreak, before
every event has happened. For a first fit, see the [getting started
article](https://chronodist.epinowcast.org/articles/chronodist.md)
instead.

A line list extracted during an outbreak holds only the events that have
happened by the extraction date. Recent cases have had less time for
long delays, so their later events are more often absent. This is right
censoring of their delays. People whose entry event falls after the
extraction date are left out altogether, which is right truncation.
`chronodist` adjusts for it with `obs_date`, the last day a date can be
recorded, as in the [observation time
schematic](https://chronodist.epinowcast.org/articles/model.html#missing)
of the model vignette. `obs_date` can be one date for the whole line
list or a column of extraction dates, one per row. The
[`as_epidist_chronodist_model()`
reference](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md)
describes both.

With `obs_date` set, an unrecorded event near it is either missing or
has not happened yet. The probability that a date is missing, `pmiss`,
weighs the two. So in real time `pmiss` can shift the delays, while with
`obs_date = Inf` it cannot, and `chronodist` leaves it out unless the
formula names it or one of its offsets. The [missing and wrong dates
article](https://chronodist.epinowcast.org/articles/missing-and-wrong-dates.html#missing-dates)
compares the choices for `pmiss` on line lists cut before every event
has happened.

On each extraction date, or cut, we compare three fits to the same
people.

- **Real-time, adjusted**: the line list as it stood on the cut, with
  `obs_date` set to the cut.
- **Real-time, unadjusted**: the same line list with `obs_date = Inf`,
  so every unrecorded date is treated as missing.
- **Retrospective**: the final data of the people in that line list,
  with `obs_date = Inf`.

The retrospective fit is the target. It sees every event of the same
people, so a real-time fit that recovers it has corrected the censoring
and truncation.

### 1.1 What are we going to do in this article

1.  Simulate an outbreak that grows, peaks on day 60 and declines, and
    cut it on days 40, 70 and 100.
2.  Fit the three models at each cut, and compare the real-time fits
    with the retrospective fit and with the truth.
3.  Do the same for two cuts of the West African Ebola line list.

### 1.2 What you will learn

- How to fit the data available on a date with `obs_date`, and how
  `obs_date = Inf` turns the adjustment off.
- How far the unadjusted fit falls from the retrospective fit before and
  after the peak, and how much the adjustment recovers.
- Why the adjustment matters little once most events of the people in a
  line list have happened.

### 1.3 What might I need to know before starting

- The [getting started
  article](https://chronodist.epinowcast.org/articles/chronodist.md) and
  the [model
  vignette](https://chronodist.epinowcast.org/articles/model.html#observation).
- The `epidist` [getting started
  vignette](https://epidist.epinowcast.org/articles/epidist.html), which
  explains right truncation for a single delay.
- The [Ebola
  article](https://chronodist.epinowcast.org/articles/ebola.md), whose
  line list and delays the second part uses.
- CmdStan for the `cmdstanr` backend, installed as the
  [README](https://chronodist.epinowcast.org/#installation) describes.

### 1.4 Packages used in this article

Code

``` r

library(chronodist)
library(epidist)
library(brms)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(tidybayes)
```

Both parts cut a line list in the same way and summarise the fits in the
same way.

Click to expand for code to cut a line list and summarise the fits

Code

``` r

# The line list as it stood on a date: dates after it are removed, and
# people with no date left are dropped.
cut_linelist <- function(data, cut, events) {
  out <- data |>
    mutate(across(all_of(events), \(x) if_else(x > cut, as.Date(NA), x))) |>
    filter(if_any(all_of(events), \(x) !is.na(x)))
  return(out)
}
# The three fits of one cut: the cut line list with and without the
# adjustment, and the final data of the same people.
cut_data <- function(data, cut_cases, cut) {
  out <- list(
    "real-time, adjusted" = list(cases = cut_cases, obs_date = cut),
    "real-time, unadjusted" = list(cases = cut_cases, obs_date = Inf),
    retrospective = list(
      cases = semi_join(data, cut_cases, by = "id"), obs_date = Inf
    )
  )
  return(out)
}
fit_levels <- c(
  "retrospective", "real-time, unadjusted", "real-time, adjusted"
)
# Posterior median and 95% interval of one fit's mean delay.
summ_text <- function(summ, ...) {
  out <- summ |>
    filter(...) |>
    mutate(
      text = sprintf("%.1f (95%% interval %.1f to %.1f)", mean, .lower, .upper)
    ) |>
    pull(text)
  return(out)
}
# Share of the final dates of the people in a cut line list that fall after
# the cut, over the events in `of`.
share_after <- function(data, cut_cases, cut, of) {
  share <- data |>
    semi_join(cut_cases, by = "id") |>
    pivot_longer(all_of(of), values_to = "date") |>
    filter(!is.na(date)) |>
    summarise(share = mean(date > cut)) |>
    pull(share)
  return(sprintf("%.0f%%", 100 * share))
}
# The per-delay max_delay of a fit as text, in the order of `delays`.
max_delay_text <- function(max_delay, delays) {
  out <- delays |>
    left_join(
      enframe(max_delay, name = "name", value = "days"),
      by = "name"
    ) |>
    mutate(
      text = paste(
        days, "days for",
        gsub("_", " ", from, fixed = TRUE), "to",
        gsub("_", " ", to, fixed = TRUE)
      )
    ) |>
    pull(text)
  return(paste(toString(head(out, -1)), "and", tail(out, 1)))
}
```

## 2 A simulated outbreak

This section simulates an outbreak with known delays, cuts it on three
days and compares the three fits with each other and with the truth.

### 2.1 Simulation

People in the community pathway have an onset and a report. People in
the hospital pathway also have a hospital admission and a death. Onset
to report has a mean of 4 days, onset to hospitalisation 5 days and
hospitalisation to death 10 days. Each date is missing with probability
0.2 and wrong with probability 0.05. Each person’s pathway is taken from
whether they are eventually admitted to hospital, which is not known at
the cut. This makes the real-time results optimistic, as the [model
vignette’s
limitations](https://chronodist.epinowcast.org/articles/model.html#limitations)
explain.

Code

``` r

sim_delays <- chronodist_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  pathway = list(c("community", "hospital"), "hospital", "hospital")
)
```

Onsets grow by 5% a day for 60 days and then decline by 5% a day.
[`simulate_chronodist()`](https://chronodist.epinowcast.org/reference/simulate_chronodist.md)
takes one growth rate, so we simulate the two phases apart and join
them. We simulate the final data, in which every event has happened, and
cut it on days 40, 70 and 100. At each cut, events after it are removed
and wrong dates fall uniformly up to the cut, as the model assumes.

Click to expand for code to simulate the line list

Code

``` r

truth <- tibble(
  delay = c("onset to report", "onset to hosp", "hosp to death"),
  mean = c(4, 5, 10),
  sd = c(2, 3, 5)
)
sim_events <- c("onset", "report", "hosp", "death")
sim_start <- as.Date("2025-01-01")
sim_peak <- sim_start + 60
sim_end <- sim_start + 120
sim_days <- c(40, 70, 100)
simulate_phase <- function(start, end, pgrowth, seed) {
  set.seed(seed)
  sim <- simulate_chronodist(
    1000, sim_delays,
    mean = pull(truth, mean), sd = pull(truth, sd),
    start = start, end = end, pgrowth = pgrowth,
    pmiss = 0.2, perror = 0.05, date_min = sim_start, max_delay = 40
  )
  return(sim)
}
sim <- list(
  growth = simulate_phase(sim_start, sim_peak, 0.05, 1),
  decline = simulate_phase(sim_peak + 1, sim_end, -0.05, 2)
)
join_phases <- function(part) {
  out <- sim |>
    map(part) |>
    bind_rows(.id = "phase") |>
    mutate(id = paste(phase, id))
  return(out)
}
sim_final <- join_phases("observed")
sim_true <- join_phases("true")
# The line list on a cut: an event is recorded only if it has happened, and
# a wrong date after the cut is redrawn uniformly up to it.
cut_simulation <- function(cut) {
  set.seed(as.numeric(cut))
  out <- sim_final |>
    mutate(across(all_of(sim_events), \(x) {
      true <- pull(sim_true, cur_column())
      x <- if_else(!is.na(true) & true <= cut, x, as.Date(NA))
      late <- coalesce(x > cut, FALSE)
      redrawn <- sim_start - 1 +
        sample.int(as.numeric(cut - sim_start) + 1, sum(late), TRUE)
      return(replace(x, late, redrawn))
    })) |>
    filter(pull(sim_true, onset) <= cut) |>
    filter(if_any(all_of(sim_events), \(x) !is.na(x)))
  return(out)
}
onsets <- sim |>
  map("true") |>
  bind_rows() |>
  count(onset)
```

Click to expand for code to plot the epidemic curve

Code

``` r

p_epicurve <- ggplot(onsets, aes(x = onset, y = n)) +
  geom_col(fill = "grey60") +
  geom_vline(xintercept = sim_start + sim_days, linetype = "dashed") +
  labs(x = "Onset date", y = "Onsets") +
  theme_epidist()
```

![True onsets by day in the simulated outbreak. The dashed lines are the
three cuts.](figures/real-time-epicurve-1.png)

Figure 2.1: True onsets by day in the simulated outbreak. The dashed
lines are the three cuts.

Code

``` r

sim_cuts <- map(sim_days, \(day) {
  cut_date <- sim_start + day
  return(cut_data(sim_final, cut_simulation(cut_date), cut_date))
}) |>
  set_names(sim_days)
```

Onsets rise to a peak of 59 a day around day 60 and then fall (Figure
[2.1](#fig:epicurve)). The line lists on days 40, 70 and 100 hold 305,
1360 and 1858 people. Of the final dates of these people, 20% fall after
day 40 and 3% after day 100.

### 2.2 Fits

Every delay is lognormal with an intercept for each parameter. The
simulation draws each earlier event from the growth or decline within
its day. The fits keep the default root curve, so they do not assume
this shape.

Code

``` r

fit_sim <- function(model_data) {
  return(epidist(
    model_data,
    formula = mu ~ 1, family = lognormal(),
    backend = "cmdstanr", chains = 2, cores = 2, seed = 101,
    refresh = 0, silent = 2
  ))
}
```

Code

``` r

sim_fits <- expand_grid(day = sim_days, fit = fit_levels) |>
  mutate(fit_obj = map2(day, fit, \(day, fit) {
    x <- pluck(sim_cuts, as.character(day), fit)
    model_data <- as_epidist_chronodist_model(
      x$cases, sim_delays,
      pathway = "pathway", obs_date = x$obs_date,
      date_min = sim_start, id = "id"
    )
    return(fit_sim(model_data))
  }))
```

Each delay takes its default `max_delay`, set from its recorded delays
in each line list. On day 40 the defaults are 17 days for onset to
report, 26 days for onset to hosp and 31 days for hosp to death in the
real-time fits. In the retrospective fit they are 20 days for onset to
report, 27 days for onset to hosp and 55 days for hosp to death.

### 2.3 Estimates

[`chronodist_delay_summary_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_summary_draws.md)
gives draws of the mean of each delay.

Click to expand for code to plot the estimates

Code

``` r

sim_draws <- sim_fits |>
  mutate(draws = map(fit_obj, \(f) {
    out <- chronodist_delay_summary_draws(f, ndraws = 500) |>
      select(.draw, delay, mean)
    return(out)
  })) |>
  select(-fit_obj) |>
  unnest(draws) |>
  mutate(
    delay = factor(delay, pull(truth, delay)),
    fit = factor(fit, fit_levels)
  )
truth_delays <- mutate(truth, delay = factor(delay, pull(truth, delay)))
p_sim <- ggplot(sim_draws, aes(x = day, y = mean, colour = fit)) +
  geom_hline(
    data = truth_delays, aes(yintercept = mean),
    linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(
    position = position_dodge(width = 12), .width = c(0.66, 0.95)
  ) +
  facet_wrap(vars(delay), scales = "free_y") +
  scale_x_continuous(breaks = sim_days) +
  scale_colour_epidist() +
  labs(x = "Cut (day)", y = "Mean delay (days)", colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 95% credible intervals of the mean of
each delay in the simulated outbreak, for the retrospective, real-time
unadjusted and real-time adjusted fits at each cut. The dashed lines are
the true means.](figures/real-time-sim-estimates-1.png)

Figure 2.2: Posterior median and 66% and 95% credible intervals of the
mean of each delay in the simulated outbreak, for the retrospective,
real-time unadjusted and real-time adjusted fits at each cut. The dashed
lines are the true means.

Hospitalisation to death is the last delay of the hospital pathway, so
its events are the most likely to fall after a cut (Figure
[2.2](#fig:sim-estimates)). Its true mean is 10 days. On day 40 the
retrospective fit gives 10.9 (95% interval 9.8 to 12.2) days. The
real-time unadjusted fit gives 8.3 (95% interval 7.3 to 9.5) and the
real-time adjusted fit 9.3 (95% interval 8.2 to 11.0). On day 70, just
after the peak, the retrospective fit gives 10.2 (95% interval 9.7 to
10.7), the real-time unadjusted fit 8.9 (95% interval 8.3 to 9.4) and
the real-time adjusted fit 10.2 (95% interval 9.5 to 11.0). On day 100
the three fits give 10.1 (95% interval 9.7 to 10.5), 9.8 (95% interval
9.4 to 10.2) and 10.1 (95% interval 9.6 to 10.6) days in the same order.
On day 100 the medians of the two real-time fits differ by 0.3 days,
against 1.0 on day 40.

## 3 The Ebola line list

This section repeats the comparison on two cuts of the West African
Ebola line list, where the truth is unknown and the retrospective fit is
the only reference.

### 3.1 Data and model

The line list, its pathways and its delays are those of the [Ebola
article](https://chronodist.epinowcast.org/articles/ebola.html#data). We
keep cases whose earliest recorded date is before December 2014, sample
500 of them, and cut the line list on 1 September and 1 November 2014.
The delays are static, with the formula and priors of the Ebola article.
Missing outcome reports differ by pathway, so each pathway has its own
probability of a missing outcome report. The pathways come from each
person’s final outcome and hospital status, which are not known at the
cut, so these results are optimistic for real-time use. [Latent outcome
pathways](https://github.com/epinowcast/chronodist/issues/2) would
remove the need to know them. Each delay takes its default `max_delay`,
set from its recorded delays in each line list. The [Ebola covariates
article](https://chronodist.epinowcast.org/articles/ebola-covariates.md)
fits delays that change over time.

Click to expand for code to prepare the line list, delays, formula and
priors

Code

``` r

url <- file.path(
  "https://raw.githubusercontent.com/epic-ic/chronofix-analysis",
  "3c1317d859772a83b46045efc48c47d153bdb808", "src", "ebola_fit",
  "rstb20160308supp1.csv"
)
ebola_events <- c("onset", "case_report", "hospitalisation", "outcome_report")
ebola <- read.csv(url) |>
  filter(
    EpiCaseDef == "confirmed", !is.na(FinalStatus), !retrospective,
    !is.na(HospitalizedEver)
  ) |>
  transmute(
    outcome = if_else(FinalStatus == "Dead", "dead", "alive"),
    pathway = paste(
      if_else(HospitalizedEver == "Yes", "hospitalised", "community"),
      outcome,
      sep = "-"
    ),
    onset = as.Date(DateOnset),
    case_report = as.Date(DateReport),
    hospitalisation = as.Date(DateHospitalCurrentAdmit),
    outcome_report = as.Date(DateOutcomeComp),
    outcome_report = if_else(
      pathway == "community-alive", as.Date(NA), outcome_report
    )
  ) |>
  mutate(first = pmin(!!!syms(ebola_events), na.rm = TRUE)) |>
  filter(!is.na(first), first < as.Date("2014-12-01"))
set.seed(20161208)
ebola <- ebola |>
  slice_sample(n = 500) |>
  mutate(id = row_number())
ebola_cuts_dates <- as.Date(c("2014-09-01", "2014-11-01"))
ebola_cuts <- map(ebola_cuts_dates, \(cut) {
  return(cut_data(ebola, cut_linelist(ebola, cut, ebola_events), cut))
}) |>
  set_names(format(ebola_cuts_dates, "%B"))

hosp <- c("hospitalised-alive", "hospitalised-dead")
ebola_delays <- chronodist_delays(
  from = c("onset", "onset", "hospitalisation", "onset"),
  to = c("case_report", "hospitalisation", "outcome_report", "outcome_report"),
  pathway = list(
    c("community-alive", "community-dead", hosp), hosp, hosp,
    "community-dead"
  ),
  name = c("report", "hosp", "outcome", "death")
)
ebola_formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1, pmissoutcomereport ~ 0 + pathway
)
ebola_prior <- c(
  prior(normal(2, 1), class = "b"),
  prior(normal(1, 1), class = "b", dpar = "shape"),
  prior(normal(2, 1), class = "b", dpar = "muhosp"),
  prior(normal(1, 1), class = "b", dpar = "shapehosp"),
  prior(normal(2, 1), class = "b", dpar = "muoutcome"),
  prior(normal(1, 1), class = "b", dpar = "shapeoutcome"),
  prior(normal(-2, 1.5), class = "b", dpar = "pmissoutcomereport")
)
```

The September and November line lists hold 196 and 411 cases. Of the
final dates of these cases, 11% fall after 1 September and 6% after 1
November.

### 3.2 Fits

We fit the three models to the September and November line lists. Each
of the six fits runs two chains of 1000 iterations.

Code

``` r

fit_ebola <- function(model_data) {
  return(epidist(
    model_data,
    formula = ebola_formula, family = Gamma(link = "log"),
    prior = ebola_prior, backend = "cmdstanr", chains = 2, cores = 2,
    warmup = 500, iter = 1000, seed = 101, refresh = 0, silent = 2
  ))
}
```

Code

``` r

ebola_fits <- expand_grid(cut = names(ebola_cuts), fit = fit_levels) |>
  mutate(fit_obj = map2(cut, fit, \(cut, fit) {
    x <- pluck(ebola_cuts, cut, fit)
    model_data <- as_epidist_chronodist_model(
      x$cases, ebola_delays,
      pathway = "pathway", obs_date = x$obs_date, id = "id"
    )
    return(fit_ebola(model_data))
  }))
```

The six fits share one formula and prior. They differ only in their line
list and `obs_date`, so gaps between them come from what each line list
holds.

### 3.3 Estimates

We take the mean of each delay for hospitalised survivors, and of onset
to outcome report for community deaths.

Click to expand for code to extract and plot the mean delays

Code

``` r

ebola_means <- function(fit) {
  rows <- epidist_strata(fit) |>
    filter(pathway %in% c("hospitalised-alive", "community-dead")) |>
    distinct(pathway, .keep_all = TRUE)
  out <- chronodist_delay_summary_draws(fit, newdata = rows, ndraws = 500) |>
    filter(
      pathway == if_else(
        delay == "onset to outcome_report", "community-dead",
        "hospitalised-alive"
      )
    ) |>
    select(.draw, delay, mean)
  return(out)
}
ebola_draws <- ebola_fits |>
  mutate(draws = map(fit_obj, ebola_means)) |>
  select(-fit_obj) |>
  unnest(draws) |>
  mutate(
    delay = sub("_", " ", delay, fixed = TRUE),
    cut = factor(cut, names(ebola_cuts)),
    fit = factor(fit, fit_levels)
  )
p_ebola <- ggplot(ebola_draws, aes(x = cut, y = mean, colour = fit)) +
  stat_pointinterval(
    position = position_dodge(width = 0.5), .width = c(0.66, 0.95)
  ) +
  facet_wrap(vars(delay), scales = "free_y") +
  scale_colour_epidist() +
  labs(x = "Cut", y = "Mean delay (days)", colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 95% credible intervals of the mean of
each delay in the Ebola line list, for the retrospective, real-time
unadjusted and real-time adjusted fits at each cut. Delays are for
hospitalised survivors, except onset to outcome report, which is for
community deaths.](figures/real-time-ebola-estimates-1.png)

Figure 3.1: Posterior median and 66% and 95% credible intervals of the
mean of each delay in the Ebola line list, for the retrospective,
real-time unadjusted and real-time adjusted fits at each cut. Delays are
for hospitalised survivors, except onset to outcome report, which is for
community deaths.

The real-time unadjusted fit is furthest from the retrospective fit for
onset to outcome report in November (Figure
[3.1](#fig:ebola-estimates)). There the retrospective fit gives 30.2
(95% interval 10.6 to 56.8) days, the real-time unadjusted fit 9.1 (95%
interval 5.8 to 16.5) and the real-time adjusted fit 10.9 (95% interval
7.0 to 25.1).

Click to expand for code to refit the November cut with the
retrospective max_delay and count long outcome reports

Code

``` r

nov <- pluck(ebola_cuts, "November")
nov_model <- function(fit, max_delay = NULL) {
  out <- as_epidist_chronodist_model(
    pluck(nov, fit, "cases"), ebola_delays,
    pathway = "pathway", obs_date = pluck(nov, fit, "obs_date"),
    max_delay = max_delay, id = "id"
  )
  return(out)
}
md_real_time <- attr(nov_model("real-time, adjusted"), "max_delay")
md_retrospective <- attr(nov_model("retrospective"), "max_delay")
nov_refit <- fit_ebola(nov_model("real-time, adjusted", md_retrospective))
refit_text <- ebola_means(nov_refit) |>
  filter(delay == "onset to outcome_report") |>
  median_qi(mean, .width = 0.95) |>
  mutate(
    text = sprintf("%.1f (95%% interval %.1f to %.1f)", mean, .lower, .upper)
  ) |>
  pull(text)
# Community-death outcome reports of people with an onset before the cut,
# and how many are more than 30 days after the onset.
long_reports <- function(cases) {
  out <- cases |>
    filter(
      pathway == "community-dead", !is.na(onset), !is.na(outcome_report),
      onset <= ebola_cuts_dates[2]
    ) |>
    summarise(n = n(), long = sum(outcome_report - onset > 30))
  return(out)
}
reports_cut <- long_reports(pluck(nov, "real-time, adjusted", "cases"))
reports_final <- long_reports(pluck(nov, "retrospective", "cases"))
```

In real time the recorded delays are cut short, so the default
`max_delay` for onset to outcome report in community deaths is 50 days
for the November cut against 342 for its retrospective fit. Refitting
the November cut with the retrospective defaults for every delay gives
10.8 (95% interval 7.0 to 21.6) days for community deaths, so the limit
does not explain the gap. By the November cut, 0 of the 14
community-death outcome reports of people with an onset before it had a
delay over 30 days, against 4 of 20 in the final data. The real-time
adjusted fit only sees the first set, so its estimate stays short.

## 4 Findings

- In the simulated outbreak on day 40, hospitalisation to death has a
  mean of 8.3 (95% interval 7.3 to 9.5) days in the real-time unadjusted
  fit, 9.3 (95% interval 8.2 to 11.0) in the real-time adjusted fit and
  10.9 (95% interval 9.8 to 12.2) in the retrospective fit, against a
  true 10. By day 100 only 3% of the final dates of the people in the
  line list fall after the cut, and the real-time unadjusted fit gives
  9.8 (95% interval 9.4 to 10.2).
- In the Ebola line list, onset to outcome report in November has a mean
  of 9.1 (95% interval 5.8 to 16.5) days in the real-time unadjusted
  fit, 10.9 (95% interval 7.0 to 25.1) in the real-time adjusted fit and
  30.2 (95% interval 10.6 to 56.8) in the retrospective fit. 17% of the
  final outcome report dates of these cases fall after the cut, against
  6% of all their dates, and for the other delays the real-time
  unadjusted and retrospective medians differ by at most 0.5 days.

## 5 Limits

- We use one simulated outbreak, one sample of 500 Ebola cases and a few
  cuts.
- The simulated delays are lognormal and the fits assume so. Real delays
  may follow another family.
- The delays do not change over time. The [Ebola covariates
  article](https://chronodist.epinowcast.org/articles/ebola-covariates.md)
  fits delays that do.
- The retrospective fit is itself a model fit, so on the Ebola data it
  shares the model’s assumptions about delays and errors.
