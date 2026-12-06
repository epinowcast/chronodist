# Real-time delays: Ebola partway through the epidemic

## 1 Introduction

### 1.1 What are we going to do in this article

1.  Cut the West African Ebola line list of the [Ebola
    article](https://samabbott.co.uk/chronodist/articles/ebola.md) at
    three dates in 2014.
2.  Fit each cut without the right truncation adjustment, and with it.
3.  Fit the final data of the same cases as the reference.
4.  Compare the estimates, and their bias against the reference, for a
    model with static delays and one where a delay changes over time.

### 1.2 What you will learn

- How to fit the data available at a date with `obs_time`, and how
  `obs_time = Inf` turns the adjustment off.
- Why missingness that differs between events and pathways matters
  partway through an outbreak.
- How the bias of fits at each date changes as more of the outbreak is
  observed.

### 1.3 What might I need to know before starting

- The [getting started
  article](https://samabbott.co.uk/chronodist/articles/chronodist.md)
  and the [model
  vignette](https://samabbott.co.uk/chronodist/articles/model.html#observation).
- The `epidist` [getting started
  vignette](https://epidist.epinowcast.org/articles/epidist.html), which
  explains right truncation for a single delay.
- The [Ebola
  article](https://samabbott.co.uk/chronodist/articles/ebola.md), which
  uses the same data and delays.

### 1.4 Packages used in this article

Code

``` r

library(chronodist)
library(brms)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tidybayes)
```

## 2 Data

The line list is the supplementary data of Garske et al. (2017),
filtered as in
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis). We
keep cases whose first recorded date is before December 2014 and sample
500 of them. Each case’s month counts four-week blocks from the first
recorded date in the sample.

Click to expand for code to prepare the line list

Code

``` r

url <- file.path(
  "https://raw.githubusercontent.com/epic-ic/chronofix-analysis",
  "3c1317d859772a83b46045efc48c47d153bdb808", "src", "ebola_fit",
  "rstb20160308supp1.csv"
)
events <- c("onset", "case_report", "hospitalisation", "outcome_report")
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
  mutate(first = pmin(!!!syms(events), na.rm = TRUE)) |>
  filter(!is.na(first), first < as.Date("2014-12-01"))
set.seed(20161208)
ebola <- ebola |>
  slice_sample(n = 500) |>
  arrange(first) |>
  mutate(month = as.numeric(first - min(first)) %/% 28)
start <- min(ebola$first)
```

To see the line list as it stood on a given date, we remove every date
after it and drop cases with no date left.

Click to expand for code to cut the line list at each date

Code

``` r

cut_linelist <- function(data, cut) {
  cut_data <- data |>
    mutate(across(all_of(events), \(x) if_else(x > cut, as.Date(NA), x))) |>
    filter(if_any(all_of(events), \(x) !is.na(x)))
  return(cut_data)
}
cuts <- as.Date(c("2014-09-01", "2014-10-01", "2014-11-01"))
map_int(cuts, \(cut) nrow(cut_linelist(ebola, cut)))
#> [1] 196 298 411
```

## 3 Models

The delays are those of the [Ebola
article](https://samabbott.co.uk/chronodist/articles/ebola.html#data-and-model).

Code

``` r

hosp <- c("hospitalised-alive", "hospitalised-dead")
delays <- chronodist_delays(
  from = c("onset", "onset", "hospitalisation", "onset"),
  to = c("case_report", "hospitalisation", "outcome_report", "outcome_report"),
  pathway = list(
    c("community-alive", "community-dead", hosp), hosp, hosp,
    "community-dead"
  ),
  name = c("report", "hosp", "outcome", "death")
)
```

We fit two models. In the first the delays are static. In the second the
log mean of onset to hospitalisation has a smooth over month.

Each event has its own probability of being missing. An unrecorded date
is either missing or not yet happened. If the model expects too few
missing dates for an event, it explains the rest with long delays.
Outcome reports are missing for most community deaths but for few
hospitalised cases, so their missingness also differs by pathway.

Code

``` r

delay_formula <- function(muhosp) {
  return(bf(
    mu ~ 0 + pathway, shape ~ 0 + pathway,
    muhosp, shapehosp ~ 0 + outcome,
    muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
    mudeath ~ 1, shapedeath ~ 1,
    perror ~ 1, pmissoutcomereport ~ 0 + pathway
  ))
}
static <- delay_formula(muhosp ~ 0 + outcome)
monthly <- delay_formula(muhosp ~ 0 + outcome + s(month, k = 4))
```

Click to expand for code to set the priors

Code

``` r

prior <- c(
  prior(normal(2, 1), class = "b"),
  prior(normal(1, 1), class = "b", dpar = "shape"),
  prior(normal(2, 1), class = "b", dpar = "muhosp"),
  prior(normal(1, 1), class = "b", dpar = "shapehosp"),
  prior(normal(2, 1), class = "b", dpar = "muoutcome"),
  prior(normal(1, 1), class = "b", dpar = "shapeoutcome"),
  prior(normal(-2, 1.5), class = "b", dpar = "pmissoutcomereport")
)
```

## 4 Fits

For each model and cut we fit three times:

- **Adjusted**: the cut line list with `obs_time` set to the cut date.
- **Unadjusted**: the cut line list with `obs_time = Inf`, so every
  unrecorded date is treated as missing.
- **Reference**: the final data of the same cases, with
  `obs_time = Inf`.

Click to expand for code to fit each model at each date

Code

``` r

fit_cd <- function(data, formula) {
  return(epidist::epidist(
    data,
    formula = formula, family = Gamma(link = "log"), prior = prior,
    backend = "cmdstanr", chains = 2, cores = 2, warmup = 500,
    iter = 1000, seed = 101, refresh = 0,
    silent = 2
  ))
}
```

Code

``` r

prepare <- function(cut, fit) {
  cases <- cut_linelist(ebola, cut)
  if (fit == "reference") {
    cases <- filter(ebola, first <= cut)
  }
  return(as_epidist_chronodist_model(
    cases, delays,
    pathway = "pathway", max_delay = 60,
    obs_time = switch(fit,
      adjusted = cut, unadjusted = Inf, reference = Inf
    )
  ))
}
fits <- expand_grid(
  model = c("static", "monthly"),
  cut = cuts,
  fit = c("adjusted", "unadjusted", "reference")
) |>
  mutate(fit_obj = pmap(list(model, cut, fit), \(model, cut, fit) {
    model_formula <- if (model == "static") static else monthly
    return(fit_cd(prepare(cut, fit), model_formula))
  }))
```

The reference keeps every case whose first recorded date is on or before
the cut, with all its later dates.

## 5 Estimates at each date against the final data

For each fit we take the mean of each delay for a case with a first date
in the week before the cut. We show hospitalised survivors for the first
three delays and community deaths for onset to outcome report (Figure
[5.1](#fig:recovery)).

Click to expand for code to extract the mean delays

Code

``` r

mean_delays <- function(fit, cut) {
  rows <- fit$data |>
    filter(pathway %in% c("hospitalised-alive", "community-dead")) |>
    distinct(pathway, .keep_all = TRUE) |>
    mutate(month = as.numeric(cut - 7 - start) %/% 28)
  delay_means <- chronodist_delay_draws(fit, newdata = rows, ndraws = 500) |>
    filter(
      pathway == if_else(
        delay == "onset to outcome_report", "community-dead",
        "hospitalised-alive"
      )
    ) |>
    select(.draw, delay, mean)
  return(delay_means)
}
draws <- fits |>
  mutate(draws = map2(fit_obj, cut, mean_delays)) |>
  select(-fit_obj) |>
  unnest(draws) |>
  mutate(
    delay = sub("_", " ", delay, fixed = TRUE),
    delay = paste0(toupper(substring(delay, 1, 1)), substring(delay, 2)),
    model = factor(
      model,
      levels = c("static", "monthly"),
      labels = c("Static delays", "Delays varying by month")
    ),
    fit = factor(fit, levels = c("reference", "unadjusted", "adjusted"))
  )
```

Click to expand for code to plot the estimates

Code

``` r

p_recovery <- ggplot(draws, aes(x = cut, y = mean, colour = fit)) +
  stat_pointinterval(
    position = position_dodge(width = 12), .width = c(0.66, 0.95)
  ) +
  facet_grid(
    delay ~ model,
    scales = "free_y", labeller = label_wrap_gen(20)
  ) +
  epidist::scale_colour_epidist() +
  labs(x = "Cut date", y = "Mean delay (days)", colour = NULL) +
  epidist::theme_epidist()
```

![Mean delays at each cut, with 66% and 95% credible intervals, for the
reference fit to the final data, the unadjusted fit and the adjusted
fit.](figures/real-time-recovery-1.png)

Figure 5.1: Mean delays at each cut, with 66% and 95% credible
intervals, for the reference fit to the final data, the unadjusted fit
and the adjusted fit.

The bias of a fit at a date is its estimate less the reference (Figure
[5.2](#fig:bias)).

Click to expand for code to plot the bias

Code

``` r

bias <- draws |>
  pivot_wider(names_from = fit, values_from = mean) |>
  pivot_longer(
    c(unadjusted, adjusted),
    names_to = "fit", values_to = "mean"
  ) |>
  mutate(bias = mean - reference)
p_bias <- ggplot(bias, aes(x = cut, y = bias, colour = fit)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  stat_pointinterval(
    position = position_dodge(width = 8), .width = c(0.66, 0.95)
  ) +
  facet_grid(
    delay ~ model,
    scales = "free_y", labeller = label_wrap_gen(20)
  ) +
  epidist::scale_colour_epidist() +
  labs(x = "Cut date", y = "Bias (days)", colour = NULL) +
  epidist::theme_epidist()
```

![Bias of the unadjusted and adjusted means at each date against the
reference, with 66% and 95% intervals.](figures/real-time-bias-1.png)

Figure 5.2: Bias of the unadjusted and adjusted means at each date
against the reference, with 66% and 95% intervals.

## 6 Findings

- The 95% interval of the bias covers zero for 24 of 24 adjusted and 24
  of 24 unadjusted estimates; the adjusted fit’s largest bias is 3.5
  days (95% interval -3.8 to 14.6; hospitalisation to outcome report,
  static delays, September cut); the unadjusted fit’s largest bias is
  -4.5 days (95% interval -23.5 to 7.2; onset to outcome report, delays
  varying by month, October cut).
- Neither fit is far from the reference at any cut. The unadjusted fit
  is close to it for every delay.
- The adjusted fit has wider intervals, because it splits each
  unrecorded date into missing and not yet happened. It leans long for
  hospitalisation to outcome report at the earliest cut.
- That split depends on the missingness model. With one probability of
  being missing for every event, the adjusted fit read the extra missing
  outcome reports of community deaths as outcomes still to come. Its
  mean onset to outcome report delay at the November cut was then two to
  three times the reference. With a probability per event, and per
  pathway for outcome reports, it is close to the reference.

## 7 Limits

- We use one sample of 500 cases and three cuts.
- The reference is itself a model fit, so it shares the model’s
  assumptions about delays and errors.
- The smooth over month has little data in the latest month before each
  cut.
- The means are of the full gamma distributions, so they depend on the
  tail beyond `max_delay`, which the data do not inform.
