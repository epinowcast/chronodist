# epidisttree and cfrnow: the case fatality ratio and its delays

## 1 Introduction

This article is for users who want a case fatality ratio and the delays
to death and recovery from a line list, and who are choosing between
`cfrnow` and `epidisttree`. For a first `epidisttree` fit, see the
[getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)
instead.

The *case fatality ratio* (CFR) is the share of cases who die. `cfrnow`
estimates it with a mixture cure model. Each case dies with probability
`prob`, after an onset to death delay, and otherwise recovers, after an
onset to recovery delay. A case with no outcome by the extraction date
is *right censored*: it may still die or recover. `cfrnow` sums over
both outcomes for such a case. `epidisttree` fits the same two delays as
two pathways, died and recovered, and adds missing and wrong dates. A
case whose outcome is not known is *open*: it may follow either pathway.
`epidisttree` sums over both pathways for an open case, weighted by the
pathway probabilities, so the CFR is the probability of the died
pathway.

We build up from a retrospective line list with every date right, to
real time, and then to missing and wrong dates.

### 1.1 What are we going to do in this article

1.  Simulate a growing outbreak with a CFR of 0.3, an onset to death
    delay and an onset to recovery delay (Table [1.1](#tab:scenarios)).
2.  Fit `cfrnow` and `epidisttree` retrospectively, and on the line
    lists available on days 40 and 60 (Table [1.2](#tab:fits)).
3.  Repeat with missing and wrong dates.
4.  Compare the CFR and the mean delays with the truth (Table
    [1.3](#tab:estimates)).

| Scenario | Line list | Dates |
|:---|:---|:---|
| Retrospective | Every outcome has happened | true |
| Real time | As known on days 40 and 60 of the outbreak | true |
| Missing and wrong dates | Retrospective, and as known on days 40 and 60 | 20% missing, 5% wrong |

Table 1.1: The scenarios. All of them use the same simulated people.
{.table}

| Fit | Model | CFR | Delays | Scenarios |
|:---|:---|:---|:---|:---|
| naive | Deaths over cases | yes | no | all |
| cfrnow | Mixture cure model with timed deaths and recoveries | yes | yes | all |
| epidisttree | Two pathways, died and recovered, with open cases | yes | yes | all |

Table 1.2: The fits. Every delay is lognormal. cfrnow and epidisttree
both read a case’s outcome from its dates. {.table}

| Scenario | Day | Fit | Naive CFR | CFR | onset to death | onset to recovery |
|:---|:---|:---|:---|:---|:---|:---|
| Retrospective | final | cfrnow | 0.30 | 0.30 (0.28 to 0.32) | 10.3 (9.9 to 10.8) | 14.6 (14.2 to 14.9) |
| Retrospective | final | epidisttree | 0.30 | 0.30 (0.28 to 0.33) | 10.3 (9.9 to 10.8) | 14.6 (14.2 to 14.9) |
| Real time | day 40 | cfrnow | 0.17 | 0.32 (0.26 to 0.38) | 11.1 (9.6 to 13.0) | 14.5 (13.6 to 15.7) |
| Real time | day 40 | epidisttree | 0.17 | 0.32 (0.26 to 0.38) | 11.1 (9.6 to 13.4) | 14.5 (13.5 to 15.6) |
| Real time | day 60 | cfrnow | 0.18 | 0.30 (0.27 to 0.33) | 10.3 (9.6 to 11.1) | 14.5 (14.1 to 15.1) |
| Real time | day 60 | epidisttree | 0.18 | 0.30 (0.27 to 0.33) | 10.3 (9.6 to 11.1) | 14.5 (14.0 to 15.1) |
| Missing and wrong dates | day 40 | cfrnow | 0.16 | 0.50 (0.37 to 0.59) | 41.9 (26.2 to 69.6) | 14.4 (12.7 to 18.2) |
| Missing and wrong dates | day 40 | epidisttree | 0.16 | 0.34 (0.27 to 0.42) | 12.7 (9.9 to 19.1) | 14.5 (12.8 to 16.8) |
| Missing and wrong dates | day 60 | cfrnow | 0.17 | 0.46 (0.41 to 0.50) | 42.5 (33.3 to 56.4) | 15.8 (14.8 to 17.1) |
| Missing and wrong dates | day 60 | epidisttree | 0.17 | 0.30 (0.27 to 0.34) | 11.1 (10.0 to 12.4) | 14.8 (14.0 to 15.7) |
| Missing and wrong dates | final | cfrnow | 0.25 | 0.25 (0.22 to 0.28) | 10.7 (10.0 to 11.5) | 15.6 (15.0 to 16.2) |
| Missing and wrong dates | final | epidisttree | 0.25 | 0.30 (0.28 to 0.32) | 10.4 (9.8 to 11.2) | 15.0 (14.5 to 15.5) |

Table 1.3: Posterior median and 90% interval of the CFR and of the mean
of each delay, in days, by scenario, day and fit. The naive CFR is
deaths over cases. {.table}

### 1.2 What you will learn

- Retrospectively, with true dates, `cfrnow` and `epidisttree` give CFRs
  of 0.30 (90% interval 0.28 to 0.32) and 0.30 (90% interval 0.28 to
  0.33), against a true 0.3, and onset to death means of 10.3 (90%
  interval 9.9 to 10.8) and 10.3 (90% interval 9.9 to 10.8) days.
- On day 40 the naive CFR is 0.17, while `cfrnow` gives 0.32 (90%
  interval 0.26 to 0.38) and `epidisttree` 0.32 (90% interval 0.26 to
  0.38).
- With missing and wrong dates on day 40, `cfrnow` gives a CFR of 0.50
  (90% interval 0.37 to 0.59) and an onset to death mean of 41.9 (90%
  interval 26.2 to 69.6) days, against a true 0.3 and 10.
- With the same dates `epidisttree` gives 0.34 (90% interval 0.27 to
  0.42) and 12.7 (90% interval 9.9 to 19.1) days.
- With missing and wrong dates retrospectively, `cfrnow` gives a CFR of
  0.25 (90% interval 0.22 to 0.28), because deaths with a missing date
  count as recoveries. `epidisttree` gives 0.30 (90% interval 0.28 to
  0.32).

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.md). The
`cfrnow` [getting started
vignette](https://epiforecasts.io/cfrnow/articles/cfrnow.html) explains
its model.

### 1.4 Packages used in this article

Code

``` r

library(epidisttree)
library(cfrnow)
library(epidist)
library(brms)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tidybayes)
```

## 2 Simulation

This section simulates the outbreak behind every scenario.

Onsets grow by 5% a day for 60 days. Each case dies with probability
0.3. Onset to death has a mean of 10 days and a standard deviation of 5.
Onset to recovery has a mean of 15 days and a standard deviation of 6.
[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
gives the same outbreak for any extraction date with the same seed. On
each extraction date, events after it are not yet recorded and cases
with a later onset are not in the line list. With missing and wrong
dates, each date is missing with probability 0.2 and wrong with
probability 0.05. A wrong date falls between the first onset day and the
extraction date.

Click to expand for code to simulate the line lists

Code

``` r

outcome_delays <- epidisttree_delays(
  from = c("onset", "onset"),
  to = c("death", "recovery"),
  pathway = list("died", "recovered")
)
truth <- tibble(
  quantity = c("CFR", "onset to death", "onset to recovery"),
  value = c(0.3, 10, 15)
)
sim_start <- as.Date("2025-01-01")
cut_days <- c("day 40" = 40, "day 60" = 60, final = Inf)
# The outbreak as recorded on one extraction date. The same seed gives the
# same people and true dates on every date.
simulate_outbreak <- function(cut, pmiss, perror) {
  set.seed(404)
  obs_date <- if (is.finite(cut)) sim_start + cut else NULL
  sim <- simulate_epidisttree(
    1000, outcome_delays,
    mean = c(10, 15), sd = c(5, 6),
    start = sim_start, end = sim_start + 60, pgrowth = 0.05,
    pathway_probs = c(0.3, 0.7), pmiss = pmiss, perror = perror,
    obs_date = obs_date, max_delay = Inf
  )
  return(sim)
}
```

A case’s outcome is known on an extraction date only once it has
happened and its date is recorded. Both `cfrnow` and `epidisttree` read
it from the death and recovery dates.

Click to expand for code to build each line list

Code

``` r

errors <- "Missing and wrong dates"
scenarios <- bind_rows(
  tibble(
    scenario = "Retrospective", day = "final", pmiss = 0, perror = 0
  ),
  tibble(
    scenario = "Real time", day = c("day 40", "day 60"), pmiss = 0,
    perror = 0
  ),
  tibble(
    scenario = errors, day = names(cut_days), pmiss = 0.2, perror = 0.05
  )
) |>
  mutate(
    sim = pmap(list(day, pmiss, perror), \(day, pmiss, perror) {
      return(simulate_outbreak(cut_days[[day]], pmiss, perror))
    })
  )
# cfrnow's line list: a death or recovery date marks the outcome.
cfrnow_linelist <- function(sim) {
  out <- transmute(
    sim$observed,
    onset_date = onset, death_date = death, recovery_date = recovery
  )
  return(out)
}
```

The outbreak has 1000 cases, of whom 301 die. The line lists of days 40
and 60 hold 341 and 1000 cases.

## 3 Fits

This section sets up the `cfrnow` and `epidisttree` fits.

`cfrnow` takes priors on the delays as `distspec` distributions. We give
both delays the same weak priors and the default `Beta(1, 1)` prior on
the CFR. `recovery_delay` makes it time recoveries, so it fits the same
two outcomes as `epidisttree`.

Code

``` r

fit_cfrnow <- function(sim, day) {
  obs_time <- if (day == "final") NULL else sim_start + cut_days[[day]]
  cfr_data <- prepare_cfr_data(cfrnow_linelist(sim), obs_time = obs_time)
  fit <- fit_cfr(
    cfr_data,
    delay = LogNormal(meanlog = Normal(2, 1), sdlog = Normal(0.5, 0.3)),
    recovery_delay = LogNormal(
      meanlog = Normal(2, 1), sdlog = Normal(0.5, 0.3)
    ),
    backend = "cmdstanr", chains = 2, cores = 2, seed = 101, refresh = 0,
    silent = 2
  )
  return(fit)
}
```

`cfrnow` drops a death dated before onset and a death more than 60 days
after it, its default `max_delay`.

`epidisttree` takes `pathway = NA` for every case, so each case may
follow either pathway. A recorded death or recovery date then fixes the
pathway, and a case with neither stays open. “died” is the first
pathway, so `ppathrecovered` is the log-odds of recovery against death.
A formula for `ppathrecovered` puts it in the model even when no case is
open.
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md)
gives the probability of each pathway, and the CFR is that of “died”.
Both delays take the default `max_delay`.

Code

``` r

fit_epidisttree <- function(sim, day) {
  obs_date <- if (day == "final") Inf else sim_start + cut_days[[day]]
  edt_data <- sim$observed |>
    mutate(pathway = NA_character_) |>
    as_epidist_tree_model(
      outcome_delays,
      pathway = "pathway", obs_date = obs_date, id = "id"
    )
  fast <- nzchar(Sys.getenv("EPIDISTTREE_FAST_KNIT"))
  fit <- epidist(
    edt_data,
    formula = bf(mu ~ 1, ppathrecovered ~ 1),
    family = lognormal(), backend = "cmdstanr",
    chains = if (fast) 1 else 2, cores = if (fast) 1 else 2,
    iter = if (fast) 500 else 2000, seed = 101, refresh = 0, silent = 2
  )
  return(fit)
}
```

Code

``` r

fits <- scenarios |>
  mutate(
    cfrnow = map2(sim, day, fit_cfrnow),
    epidisttree = map2(sim, day, fit_epidisttree)
  )
```

Every fit is on the line list of its day, so the real-time fits see only
what was known then.

## 4 Estimates

This section compares the CFR and the mean delays with the truth, one
scenario at a time.

Click to expand for code to collect and plot the estimates

Code

``` r

cfrnow_draws <- function(fit) {
  out <- as_draws_df(fit) |>
    as_tibble() |>
    transmute(
      .draw,
      CFR = plogis(b_prob_Intercept),
      `onset to death` = exp(b_Intercept + exp(b_sigma_Intercept)^2 / 2),
      `onset to recovery` = exp(
        b_rmu_Intercept + exp(b_rsigma_Intercept)^2 / 2
      )
    ) |>
    pivot_longer(-.draw, names_to = "quantity")
  return(out)
}
epidisttree_draws <- function(fit) {
  delays <- epidisttree_delay_summary_draws(fit, ndraws = 500) |>
    ungroup() |>
    distinct(.draw, delay, .keep_all = TRUE) |>
    transmute(.draw, quantity = delay, value = mean)
  cfr <- epidisttree_pathway_draws(fit, ndraws = 500) |>
    filter(pathway == "died") |>
    distinct(.draw, .keep_all = TRUE) |>
    transmute(.draw, quantity = "CFR", value = prob)
  return(bind_rows(cfr, delays))
}
draws <- fits |>
  select(scenario, day, cfrnow, epidisttree) |>
  pivot_longer(c(cfrnow, epidisttree), names_to = "fit", values_to = "obj") |>
  filter(!map_lgl(obj, is.null)) |>
  mutate(draws = map2(obj, fit, \(obj, fit) {
    out <- if (fit == "cfrnow") cfrnow_draws(obj) else epidisttree_draws(obj)
    return(out)
  })) |>
  select(-obj) |>
  unnest(draws)
summaries <- draws |>
  group_by(scenario, day, fit, quantity) |>
  median_qi(value, .width = 0.9) |>
  ungroup()
```

Code

``` r

plot_draws <- draws |>
  mutate(
    scenario = factor(scenario, unique(scenarios$scenario)),
    day = factor(day, names(cut_days))
  )
p_estimates <- ggplot(
  plot_draws, aes(x = value, y = day, colour = fit)
) +
  geom_vline(
    data = truth, aes(xintercept = value),
    linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(
    .width = c(0.66, 0.9), position = position_dodge(width = 0.5)
  ) +
  facet_grid(
    rows = vars(scenario), cols = vars(quantity), scales = "free_x"
  ) +
  scale_y_discrete(limits = rev) +
  scale_colour_epidist() +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 90% credible intervals of the CFR and of
the mean of each delay in days, by scenario, day and fit. The dashed
lines are the true values.](figures/cfrnow-estimates-plot-1.png)

Figure 4.1: Posterior median and 66% and 90% credible intervals of the
CFR and of the mean of each delay in days, by scenario, day and fit. The
dashed lines are the true values.

Figure [4.1](#fig:estimates-plot) shows that the `epidisttree` CFR
intervals cover the true 0.3 in every scenario and on every day, while
with missing and wrong dates the `cfrnow` CFR falls below it
retrospectively and rises above it in real time. With true dates both
fits put the mean onset to recovery slightly below its true 15 days.

### 4.1 Retrospective

Retrospectively, with true dates, `cfrnow` gives a CFR of 0.30 (90%
interval 0.28 to 0.32), against a naive 0.30 and a true 0.3 (Figure
[4.1](#fig:estimates-plot)). `epidisttree` gives 0.30 (90% interval 0.28
to 0.33). Onset to death has a mean of 10.3 (90% interval 9.9 to 10.8)
days with `cfrnow` and 10.3 (90% interval 9.9 to 10.8) with
`epidisttree`, against a true 10. Onset to recovery has a mean of 14.6
(90% interval 14.2 to 14.9) and 14.6 (90% interval 14.2 to 14.9) days,
against a true 15.

### 4.2 Real time

On day 40 the naive CFR is 0.17, because many cases have no outcome yet.
`cfrnow` gives 0.32 (90% interval 0.26 to 0.38) and `epidisttree` 0.32
(90% interval 0.26 to 0.38). On day 60 the naive CFR is 0.18, `cfrnow`
gives 0.30 (90% interval 0.27 to 0.33) and `epidisttree` 0.30 (90%
interval 0.27 to 0.33). Onset to death has a mean of 11.1 (90% interval
9.6 to 13.0) days with `cfrnow` and 11.1 (90% interval 9.6 to 13.4) with
`epidisttree` on day 40. Both models sum over the two outcomes for a
case with no outcome yet, so with true dates they agree.

### 4.3 Missing and wrong dates

With missing and wrong dates, a death whose date is missing looks to
`cfrnow` like a case with no outcome. Retrospectively it counts as a
recovery. `cfrnow` gives a retrospective CFR of 0.25 (90% interval 0.22
to 0.28), against a true 0.3. `epidisttree` keeps such a case open, and
the missing onset dates tell it how often a date is missing, so it gives
0.30 (90% interval 0.28 to 0.32). Onset to death has a mean of 10.7 (90%
interval 10.0 to 11.5) days with `cfrnow` and 10.4 (90% interval 9.8 to
11.2) with `epidisttree`. Onset to recovery has a mean of 15.6 (90%
interval 15.0 to 16.2) and 15.0 (90% interval 14.5 to 15.5) days. In
real time a recovery whose date is missing stays without an outcome.
`cfrnow` reads a case that stays without an outcome for long as more
likely to die, as its [getting started
vignette](https://epiforecasts.io/cfrnow/articles/cfrnow.html#recovery-timing)
notes. On day 40 it gives a CFR of 0.50 (90% interval 0.37 to 0.59) and
on day 60 0.46 (90% interval 0.41 to 0.50). Wrong death dates far after
onset lengthen onset to death to 41.9 (90% interval 26.2 to 69.6) days
on day 40. `epidisttree` reads an open case as possibly missing its
outcome date, and gives each recorded date a probability of being wrong.
It gives a CFR of 0.34 (90% interval 0.27 to 0.42) on day 40 and 0.30
(90% interval 0.27 to 0.34) on day 60, with onset to death means of 12.7
(90% interval 9.9 to 19.1) and 11.1 (90% interval 10.0 to 12.4) days.

## 5 Limits

- Each scenario uses one simulated line list and one seed.
- The CFR is constant over time.
- The probability that a date is missing is shared by every event, so
  missing onsets tell `epidisttree` how often an outcome date is
  missing. If outcome dates go missing more often than onsets, that
  needs a `pmiss` offset with a prior.
- Every delay is lognormal, in the simulation and in the fits.

## References
