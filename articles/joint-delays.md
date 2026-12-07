# chronodist and epidist: when to model delays jointly

## 1 Introduction

### 1.1 What are we going to do in this article

1.  Simulate one delay with `epidist`, and fit it with `epidist` and
    with `chronodist`.
2.  Simulate one delay with `chronodist`, and fit it with both.
3.  Simulate a chain of delays with missing and wrong dates, and fit
    each delay on its own with `epidist` and all of them jointly with
    `chronodist`.

### 1.2 What you will learn

- With one delay and no wrong or missing dates, `chronodist` and
  `epidist` estimate the same delay.
- Joint delays matter when dates within a chain are missing or wrong.
- Where to look when delays and incidence have to be estimated together.

### 1.3 What might I need to know before starting

- The [getting started
  article](https://chronodist.epinowcast.org/articles/chronodist.md) and
  the [model
  vignette](https://chronodist.epinowcast.org/articles/model.md).
- The `epidist` [getting started
  vignette](https://epidist.epinowcast.org/articles/epidist.html), whose
  simulation we reuse.

### 1.4 Packages used in this article

Code

``` r

library(chronodist)
library(epidist)
library(brms)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tidybayes)
```

## 2 One delay

This section fits one delay simulated by each package, then compares the
estimates.

`chronodist` fits a tree of delays as an `epidist` model ([Howes et al.
2026](#ref-epidist)). Both models marginalise over the unknown times of
each event within its day, using the double censored and truncated pmf
of `primarycensored` ([Abbott, Brand, et al.
2026](#ref-primarycensored)). In `epidist` this is the marginal model.
With one delay, both dates recorded and no errors, each person’s term is
that of the `epidist` marginal model. It corrects right censoring by
keeping people whose later events have not happened yet, where `epidist`
corrects right truncation by dividing by the probability that the delay
has ended, as the [model
vignette](https://chronodist.epinowcast.org/articles/model.html#epidist-models)
sets out.

### 2.1 Simulated with epidist

We follow the `epidist` getting started vignette. Cases grow by 20% a
day, the delay from symptom onset to notification is lognormal with a
meanlog of 1.6 and a sdlog of 0.5, and the line list is extracted on day
25. Cases notified after day 25 are not in the line list. We sample 200
of the rest.

Click to expand for code to simulate the line list

Code

``` r

truth <- tibble(
  delay = "onset to report",
  mu = 1.6,
  sigma = 0.5
) |>
  add_summaries(family = "lognormal")
outbreak_start <- as.Date("2024-02-01")
set.seed(101)
epidist_obs <- simulate_gillespie(r = 0.2, seed = 101) |>
  simulate_secondary(dist = rlnorm, meanlog = truth$mu, sdlog = truth$sigma) |>
  simulate_dates(outbreak_start_date = outbreak_start, obs_time = 25) |>
  filter(sdate_lwr < obs_date) |>
  slice_sample(n = 200)
```

`epidist` takes the pairs of dates with
[`as_epidist_linelist_data()`](https://epidist.epinowcast.org/reference/as_epidist_linelist_data.html).
`chronodist` takes the same line list with one delay. Every case in it
has been notified, so we set `entry = "report"`. This conditions each
case on a notification by the extraction date, as the truncation in
`epidist` does. In `epidist` the extraction date is a time, so a
notification on that day comes after it. In `chronodist` the extraction
date is the last day a date can be recorded, so we set it to the day
before.

Code

``` r

epidist_data <- as_epidist_linelist_data(
  epidist_obs,
  pdate_lwr = "pdate_lwr", sdate_lwr = "sdate_lwr", obs_date = "obs_date"
) |>
  as_epidist_marginal_model()
one_delay <- chronodist_delays("onset", "report")
chronodist_data <- epidist_obs |>
  transmute(
    id = case, onset = pdate_lwr, report = sdate_lwr,
    obs_date = obs_date - 1
  ) |>
  as_epidist_chronodist_model(
    one_delay,
    obs_date = "obs_date", entry = "report", id = "id"
  )
```

Every fit in this article calls
[`epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
with a lognormal delay and the same settings.

Code

``` r

fit_delay <- function(data) {
  fit <- epidist(
    data,
    family = lognormal(), backend = "cmdstanr", chains = 2, cores = 2,
    seed = 101, refresh = 0, silent = 2
  )
  return(fit)
}
```

Code

``` r

epidist_sim_fits <- list(
  epidist = epidist_data,
  chronodist = chronodist_data
) |>
  map(fit_delay)
```

### 2.2 Simulated with chronodist

We simulate the same delay with
[`simulate_chronodist()`](https://chronodist.epinowcast.org/reference/simulate_chronodist.md),
with no wrong or missing dates. Cases grow by 10% a day for 40 days, and
the line list is extracted on day 40. A case with no notification by
then has not been notified yet. `epidist` drops these cases and
`chronodist` keeps their onsets.

Click to expand for code to simulate and prepare the line list

Code

``` r

sim_start <- as.Date("2025-01-01")
sim_obs_date <- sim_start + 40
set.seed(202)
chronodist_obs <- simulate_chronodist(
  300, one_delay,
  mean = truth$mean, sd = truth$sd,
  start = sim_start, end = sim_obs_date,
  pgrowth = 0.1, pmiss = 0, perror = 0,
  obs_date = sim_obs_date
)$observed
# epidist's extraction date is the day after the last recorded date.
epidist_data_cd <- chronodist_obs |>
  filter(!is.na(report)) |>
  mutate(obs_date = sim_obs_date + 1) |>
  as_epidist_linelist_data(
    pdate_lwr = "onset", sdate_lwr = "report", obs_date = "obs_date"
  ) |>
  as_epidist_marginal_model()
chronodist_data_cd <- as_epidist_chronodist_model(
  chronodist_obs, one_delay,
  obs_date = sim_obs_date, id = "id"
)
```

Code

``` r

chronodist_sim_fits <- list(
  epidist = epidist_data_cd,
  chronodist = chronodist_data_cd
) |>
  map(fit_delay)
```

### 2.3 The estimates

[`delay_summary_draws()`](https://epidist.epinowcast.org/reference/delay_summary_draws.html)
gives draws of the `epidist` delay, and
[`chronodist_delay_summary_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_summary_draws.md)
those of the `chronodist` delay. Both add the mean and standard
deviation with
[`add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).

Click to expand for code to collect and plot the estimates

Code

``` r

delay_means <- function(fit, model) {
  if (model == "epidist") {
    draws <- delay_summary_draws(fit, ndraws = 500) |>
      mutate(delay = "onset to report")
  } else {
    draws <- chronodist_delay_summary_draws(fit, ndraws = 500)
  }
  out <- draws |>
    ungroup() |>
    select(.draw, delay, mean, sd)
  return(out)
}
collect_fits <- function(fits) {
  out <- fits |>
    imap(delay_means) |>
    bind_rows(.id = "model")
  return(out)
}
long_summaries <- function(x) {
  out <- x |>
    pivot_longer(c(mean, sd), names_to = "summary", values_to = "value") |>
    mutate(summary = if_else(summary == "mean", "Mean", "Standard deviation"))
  return(out)
}
plot_delay_summaries <- function(draws, truth, facets) {
  p <- ggplot(draws, aes(x = value, y = model)) +
    geom_vline(
      data = truth, aes(xintercept = value),
      linetype = "dashed", colour = "grey50"
    ) +
    stat_pointinterval(aes(colour = model), .width = c(0.66, 0.95)) +
    facet_wrap(facets, scales = "free_x", nrow = 2) +
    scale_colour_epidist() +
    labs(x = "Delay (days)", y = NULL) +
    theme_epidist() +
    theme(legend.position = "none")
  return(p)
}
one_delay_draws <- list(
  "Simulated with epidist" = collect_fits(epidist_sim_fits),
  "Simulated with chronodist" = collect_fits(chronodist_sim_fits)
) |>
  bind_rows(.id = "simulation") |>
  long_summaries() |>
  mutate(simulation = factor(simulation, unique(simulation)))
p_one_delay <- plot_delay_summaries(
  one_delay_draws, long_summaries(truth), vars(simulation, summary)
)
```

![Posterior median and 66% and 95% credible intervals of the mean and
standard deviation of onset to notification, from each model and each
simulation. The dashed lines are the true
values.](figures/joint-delays-one-delay-1.png)

Figure 2.1: Posterior median and 66% and 95% credible intervals of the
mean and standard deviation of onset to notification, from each model
and each simulation. The dashed lines are the true values.

On the `epidist` simulation the mean delay is 5.3 (90% interval 4.9 to
5.9) days with `epidist` and 5.5 (90% interval 5.0 to 6.1) with
`chronodist` (Figure [2.1](#fig:one-delay)). On the `chronodist`
simulation it is 6.0 (90% interval 5.5 to 6.7) days with `epidist` and
5.6 (90% interval 5.2 to 6.0) with `chronodist`. The true mean is 5.6
days.

## 3 A chain of delays

This section simulates a chain of three events with missing and wrong
dates, fits each delay with `epidist` and the chain with `chronodist`,
and compares the estimates. The [model
schematic](https://chronodist.epinowcast.org/articles/model.html#several-delays)
shows how a chain links its delays.

The models differ when a line list records several dates per person.
`epidist` fits one delay at a time from the people with both of its
dates. `chronodist` fits every delay at once, so a missing date in the
middle of a chain still links the dates on either side ([Ward et al.
2022](#ref-ward2022transmission)). It also gives each recorded date a
probability of being wrong ([Knock and Nash 2026](#ref-chronofix)).

We simulate 600 people with an onset, a hospital admission and a death.
Onset to hospitalisation has a mean of 5 days and hospitalisation to
death a mean of 10 days. Each date, including the onset, is missing with
probability 0.3 and wrong with probability 0.05. People with no recorded
date are not in the line list. All events have happened, so there is no
censoring or truncation, and the `chronodist` fit sets `obs_date = Inf`.
This fit is not set up for a line list extracted during an outbreak; the
[real-time
article](https://chronodist.epinowcast.org/articles/real-time.md) covers
that case. The simulation truncates each delay at 40 days, which holds
more than 99.9% of hospitalisation to death, and the `chronodist` fit
uses the same `max_delay`.

Code

``` r

chain_delays <- chronodist_delays(
  from = c("onset", "hosp"),
  to = c("hosp", "death")
)
```

Click to expand for code to simulate the line list

Code

``` r

chain_truth <- tibble(
  delay = c("onset to hosp", "hosp to death"),
  mean = c(5, 10),
  sd = c(3, 5)
)
set.seed(303)
chain_obs <- simulate_chronodist(
  600, chain_delays,
  mean = chain_truth$mean, sd = chain_truth$sd,
  start = sim_start, end = sim_start + 60,
  pgrowth = 0, pmiss = 0.3, perror = 0.05,
  max_delay = 40
)$observed
```

For `epidist`, each delay uses the people with both of its dates. A
wrong date can give a negative delay, which `epidist` cannot fit, so we
drop those pairs.

Click to expand for code to prepare the pairs of dates

Code

``` r

pair_data <- function(from, to) {
  out <- chain_obs |>
    select(id, pdate = all_of(from), sdate = all_of(to)) |>
    filter(!is.na(pdate), !is.na(sdate), sdate >= pdate) |>
    # Every event has happened, so the extraction date is long after.
    mutate(obs_date = max(sdate) + 365) |>
    as_epidist_linelist_data(
      pdate_lwr = "pdate", sdate_lwr = "sdate", obs_date = "obs_date"
    ) |>
    as_epidist_marginal_model()
  return(out)
}
chain_pairs <- list(
  "onset to hosp" = pair_data("onset", "hosp"),
  "hosp to death" = pair_data("hosp", "death")
)
```

Code

``` r

chain_epidist <- map(chain_pairs, fit_delay)
chain_data <- as_epidist_chronodist_model(
  chain_obs, chain_delays,
  obs_date = Inf, max_delay = 40, id = "id"
)
chain_chronodist <- fit_delay(chain_data)
```

Click to expand for code to collect and plot the estimates

Code

``` r

chain_epidist_draws <- chain_epidist |>
  map(delay_summary_draws, ndraws = 500) |>
  bind_rows(.id = "delay")
chain_draws <- bind_rows(
  epidist = chain_epidist_draws,
  chronodist = chronodist_delay_summary_draws(chain_chronodist, ndraws = 500),
  .id = "model"
) |>
  ungroup() |>
  select(model, .draw, delay, mean, sd) |>
  long_summaries() |>
  mutate(delay = factor(delay, chain_truth$delay))
chain_truth_long <- chain_truth |>
  long_summaries() |>
  mutate(delay = factor(delay, chain_truth$delay))
p_chain <- plot_delay_summaries(
  chain_draws, chain_truth_long, vars(delay, summary)
)
```

![Posterior median and 66% and 95% credible intervals of the mean and
standard deviation of each delay in the chain, from epidist fitted to
each pair of dates and from chronodist fitted to every date. The dashed
lines are the true values.](figures/joint-delays-chain-1.png)

Figure 3.1: Posterior median and 66% and 95% credible intervals of the
mean and standard deviation of each delay in the chain, from epidist
fitted to each pair of dates and from chronodist fitted to every date.
The dashed lines are the true values.

Each `epidist` fit uses 279 and 280 of the 585 people. `chronodist` uses
every recorded date. The mean of hospitalisation to death is 11.1 (90%
interval 10.5 to 11.7) days with `epidist` and 10.1 (90% interval 9.6 to
10.6) with `chronodist`, against a true 10 (Figure [3.1](#fig:chain)).
Its standard deviation is 6.3 (90% interval 5.7 to 7.1) days with
`epidist` and 4.9 (90% interval 4.4 to 5.6) with `chronodist`, against a
true 5.

## 4 When to model delays jointly

- With one delay and no wrong or missing dates, the two models gave
  similar estimates on both simulations (Figure [2.1](#fig:one-delay)),
  so `epidist` is the simpler choice. `chronodist` also fits trees of
  delays and wrong and missing dates.
- With a chain of dates where some are missing or wrong, `chronodist`
  used every recorded date and gave each one a probability of being
  wrong (Figure [3.1](#fig:chain)).
- Both corrected for delays that had not ended in these simulations,
  `epidist` through right truncation and `chronodist` through right
  censoring. The [real-time
  article](https://chronodist.epinowcast.org/articles/real-time.md)
  shows `chronodist` correcting it across a tree of delays.
- Neither estimates incidence. When delays and case counts have to be
  estimated together, for example to nowcast cases that are not yet
  reported, see `epinowcast` ([Abbott et al. 2024](#ref-epinowcast)) and
  `EpiNow2` ([Abbott, Hellewell, et al. 2026](#ref-epinow2)).
- Park et al. ([2024](#ref-park2024estimating)) review delay estimation
  and Charniga et al. ([2024](#ref-charniga2024best)) give a checklist
  for applied work.

## 5 Limits

- Each comparison uses one simulated line list and one seed.
- The chain has no censoring or truncation.
- For `epidist` we drop pairs with a negative delay rather than model
  them.
- Every delay is lognormal, in the simulations and in the fits.

## References

Abbott, Sam, Sam Brand, James Mba Azam, Carl Pearson, Sebastian Funk,
and Kelly Charniga. 2026. *Primarycensored: Primary Event Censored
Distributions*. <https://doi.org/10.5281/zenodo.13632839>.

Abbott, Sam, Joel Hellewell, Katharine Sherratt, et al. 2026. *EpiNow2:
Estimate Real-Time Case Counts and Time-Varying Epidemiological
Parameters*. <https://doi.org/10.5281/zenodo.3957489>.

Abbott, Sam, Adrian Lison, Sebastian Funk, et al. 2024. *Epinowcast:
Flexible Hierarchical Nowcasting*.
<https://doi.org/10.5281/zenodo.5637165>.

Charniga, Kelly et al. 2024. “Best Practices for Estimating and
Reporting Epidemiological Delay Distributions of Infectious Diseases.”
*PLOS Computational Biology* 20 (10): e1012520.
<https://doi.org/10.1371/journal.pcbi.1012520>.

Howes, Adam, Sang Woo Park, and Sam Abbott. 2026. *Epidist: Estimate
Epidemiological Delay Distributions with ’Brms’*.
<https://doi.org/10.5281/zenodo.14213017>.

Knock, Ed, and Rebecca Nash. 2026. *Chronofix: Probabilistic Line List
Date Correction and Delay Estimation*.
<https://github.com/epic-ic/chronofix>.

Park, Sang Woo et al. 2024. “Estimating Epidemiological Delay
Distributions for Infectious Diseases.” *medRxiv*, ahead of print.
<https://doi.org/10.1101/2024.01.12.24301247>.

Ward, Thomas, Rachel Christie, Robert S Paton, Fergus Cumming, and
Christopher E Overton. 2022. “Transmission Dynamics of Monkeypox in the
United Kingdom: Contact Tracing Study.” *BMJ* 379.
<https://doi.org/10.1136/bmj-2022-073153>.
