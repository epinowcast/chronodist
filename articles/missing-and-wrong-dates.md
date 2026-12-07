# Missing and wrong dates

## 1 Introduction

This article is for people choosing how `chronodist` models dates that
are missing or wrong. By default one probability that a date is missing
(`pmiss`) and one that it is wrong (`perror`) are shared by every event,
and a wrong date is uniform over the window. Each can be made richer: an
*offset* gives an event its own probability, a formula lets a
probability vary with a covariate, and an *error family* puts wrong
dates near the true date. The [model
article](https://chronodist.epinowcast.org/articles/model.html#missing)
defines these. Here we simulate line lists where the default is wrong in
one way at a time, and fit each with the default and a richer model.

### 1.1 What are we going to do in this article

1.  Simulate five line lists in Table [1.1](#tab:scenarios).
2.  Fit each with the models in Table [1.2](#tab:fits).
3.  Show that `pmiss` does not move the delays once every event has
    happened.
4.  Compare the estimated probabilities and delays with the truth in
    line lists cut before every event has happened.
5.  Compare the cost of each fit.

| Line list | Missingness | Errors |
|:---|:---|:---|
| shared | 0.2 for every event | 0.05, uniform |
| per-event missing | onset 0.4, report 0.05, hosp 0.15, death 0.3 | 0.05, uniform |
| two sites | 0.1 at site a, 0.4 at site b | 0.05, uniform |
| per-event errors | 0.2 for every event | onset 0.2, others 0.02, uniform |
| near and far errors | 0.2 for every event | 0.15: 70% Laplace with scale 2 days, 30% uniform |

Table 1.1: The simulated line lists. {.table}

| Fit | Model | Line lists |
|:---|:---|:---|
| default | one `pmiss` and one `perror`, uniform errors | all |
| pmiss by event | `pmissreport ~ 1`, `pmisshosp ~ 1` and `pmissdeath ~ 1` | per-event missing |
| pmiss by site | `pmiss ~ site` | two sites |
| perror by event | `perroronset ~ 1` | per-event errors |
| laplace | `chronodist_family(error = "laplace")` | near and far errors |
| uniform + laplace | `chronodist_family(error = c("uniform", "laplace"))` | near and far errors |

Table 1.2: The fits. Every fit uses `chronodist`. {.table
style="width:100%;"}

### 1.2 What you will learn

- When every event has happened, `pmiss` does not affect the delays, so
  `chronodist` leaves it out unless the formula names it or one of its
  offsets.
- In a line list cut before every event has happened, the shared default
  can read the extra unrecorded dates of an often missing event as
  events still to come. In this line list the shift in the delays was
  small against their posterior width, and per-event offsets recovered
  each event’s missing rate.
- A covariate on the shared `pmiss` recovers rates that differ by site.
  Here the delays were the same with and without it.
- A shared `perror` averages over events, and the delays change little
  when one event is wrong more often.
- Uniform errors read wrong dates near the true date as more variable
  delays and miss most of the errors. An error mixture recovers the
  delays and the error probability. A kernel alone stretches its scale
  to cover the dates that are far off, which widens the longest delay.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://chronodist.epinowcast.org/articles/chronodist.md) and
the
[error](https://chronodist.epinowcast.org/articles/model.html#errors)
and
[missingness](https://chronodist.epinowcast.org/articles/model.html#missing)
sections of the model article. For missingness in a real line list, see
the [Ebola
article](https://chronodist.epinowcast.org/articles/ebola.md), and for
line lists cut before every event has happened, the [real-time
article](https://chronodist.epinowcast.org/articles/real-time.md).

### 1.4 Packages used in this article

We use `chronodist`, `epidist`, CmdStan, `dplyr`, `tidyr`, `purrr`,
`ggplot2` and `tidybayes`.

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

This section sets up the delays and simulates the line lists in Table
[1.1](#tab:scenarios). Each line list holds about 600 people with onsets
over 90 days, growing by 2% a day. The delays run from onset to report,
from onset to hospitalisation and from hospitalisation to death. Each
line list is extracted on the last onset day, so recent cases have dates
still to come. One more copy of the per-event missing line list is
extracted 120 days later, once every event has happened.

Code

``` r

delays <- chronodist_delays(
  c("onset", "onset", "hosp"), c("report", "hosp", "death"),
  name = c("report", "hosp", "death")
)
```

These are the three delays of every line list.

Click to expand for code to simulate the line lists

Code

``` r

delay_names <- c("onset to report", "onset to hosp", "hosp to death")
true_delays <- tibble(
  delay = delay_names, mean = c(4, 6, 10), sd = c(2, 3, 5)
)
events <- c("onset", "report", "hosp", "death")
start <- as.Date("2025-01-01")
end <- start + 89
simulate_line_list <- function(seed, n = 600, pmiss = 0.2, perror = 0.05,
                               obs = end, ...) {
  set.seed(seed)
  sim <- simulate_chronodist(
    n, delays,
    mean = true_delays$mean, sd = true_delays$sd,
    start = start, end = end, pgrowth = 0.02,
    pmiss = pmiss, perror = perror, obs_date = obs, max_delay = 60, ...
  )
  return(mutate(sim$observed, id = row_number()))
}
sims <- list(
  shared = simulate_line_list(1),
  `per-event missing` = simulate_line_list(
    2,
    pmiss = c(onset = 0.4, report = 0.05, hosp = 0.15, death = 0.3)
  ),
  `two sites` = bind_rows(
    a = simulate_line_list(3, n = 300, pmiss = 0.1),
    b = simulate_line_list(4, n = 300, pmiss = 0.4),
    .id = "site"
  ) |>
    mutate(id = row_number()),
  `per-event errors` = simulate_line_list(
    5,
    perror = c(onset = 0.2, report = 0.02, hosp = 0.02, death = 0.02)
  ),
  `near and far errors` = simulate_line_list(
    6,
    perror = 0.15, error = c("uniform", "laplace"),
    errortheta = c(0.3, 0.7), errorscale = 2
  )
)
# The per-event missing line list extracted once every event has happened.
retro <- simulate_line_list(
  2,
  pmiss = c(onset = 0.4, report = 0.05, hosp = 0.15, death = 0.3),
  obs = end + 120
)
# The true probability of each event in each line list.
truth_probs <- bind_rows(
  tibble(
    line_list = "shared", event = events, pmiss = 0.2, perror = 0.05
  ),
  tibble(
    line_list = "per-event missing", event = events,
    pmiss = c(0.4, 0.05, 0.15, 0.3), perror = 0.05
  ),
  tibble(
    line_list = "two sites", site = rep(c("a", "b"), each = 4),
    event = rep(events, 2), pmiss = rep(c(0.1, 0.4), each = 4),
    perror = 0.05
  ),
  tibble(
    line_list = "per-event errors", event = events, pmiss = 0.2,
    perror = c(0.2, 0.02, 0.02, 0.02)
  ),
  tibble(
    line_list = "near and far errors", event = events, pmiss = 0.2,
    perror = 0.15
  )
)
```

The line lists hold 574 to 587 people, as people with no recorded date,
or with an onset after the extraction date, are left out. Each is one
simulated dataset, so the intervals below are posterior intervals for
that dataset, not spread across repeated simulations.

## 3 Fits

This section defines a function to fit and summarise a model, then fits
every model in Table [1.2](#tab:fits). Each fit runs two chains in
parallel and uses the default `max_delay` of each delay.

Click to expand for code to fit and summarise a model

Code

``` r

fit_chronodist <- function(sim, formula = brms::bf(mu ~ 1),
                           error = "uniform", obs = end) {
  model_data <- as_epidist_chronodist_model(
    sim, delays,
    obs_date = obs, id = "id"
  )
  fit <- epidist(
    model_data,
    formula = formula, family = chronodist_family(error = error),
    backend = "cmdstanr", chains = 2, cores = 2, seed = 1, refresh = 0,
    silent = 2
  )
  delay_draws <- chronodist_delay_summary_draws(fit) |>
    filter(delay %in% delay_names) |>
    select(delay, .draw, mean, sd)
  probs <- chronodist_prob_draws(fit)
  draws <- posterior::as_draws_df(fit)
  # The kernel's scale and its mixing weight, the uniform family being the
  # reference of the softmax.
  kernel <- NULL
  if ("b_errorscale_Intercept" %in% names(draws)) {
    weight <- if ("b_errorthetalaplace_Intercept" %in% names(draws)) {
      plogis(draws$b_errorthetalaplace_Intercept)
    } else {
      1
    }
    kernel <- tibble(
      .draw = seq_len(nrow(draws)),
      scale = exp(draws$b_errorscale_Intercept), weight = weight
    )
  }
  conv <- draws |>
    posterior::subset_draws("^b_", regex = TRUE) |>
    posterior::summarise_draws("rhat", "ess_bulk")
  return(list(
    delays = delay_draws,
    probs = select(probs, any_of(c("site", "event", ".draw", "pmiss", "perror"))),
    kernel = kernel,
    max_delay = attr(model_data, "max_delay"),
    # Wall time of sampling, with the chains in parallel.
    seconds = max(rowSums(rstan::get_elapsed_time(fit$fit))),
    rhat = max(conv$rhat, na.rm = TRUE),
    ess = min(conv$ess_bulk, na.rm = TRUE)
  ))
}
```

Code

``` r

fit_default <- map(sims, fit_chronodist)
```

The default model, with one shared `pmiss` and `perror` and uniform
errors, is fitted to every line list.

Code

``` r

by_event <- brms::bf(mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1, pmissdeath ~ 1)
fit_pmiss_event <- fit_chronodist(sims[["per-event missing"]], by_event)
fit_pmiss_site <- fit_chronodist(
  sims[["two sites"]], brms::bf(mu ~ 1, pmiss ~ site)
)
fit_perror_event <- fit_chronodist(
  sims[["per-event errors"]], brms::bf(mu ~ 1, perroronset ~ 1)
)
fit_laplace <- fit_chronodist(sims[["near and far errors"]], error = "laplace")
fit_mixture <- fit_chronodist(
  sims[["near and far errors"]],
  error = c("uniform", "laplace")
)
```

Code

``` r

fit_retro_default <- fit_chronodist(retro, obs = Inf)
fit_retro_event <- fit_chronodist(retro, by_event, obs = Inf)
```

Each richer model is fitted to the line list it is built for. The line
list extracted after every event has happened is fitted with the default
and with the per-event offsets. Both fits use `obs_date = Inf`, which
turns off right censoring and right truncation. Onset takes the shared
`pmiss` in the per-event fit, and the other events each have an offset.

The default `max_delay` in the shared line list is 17 days for onset to
report, 23 for onset to hospitalisation and 45 for hospitalisation to
death.

Click to expand for code to combine the fits

Code

``` r

fits <- list(
  list(line_list = "shared", fit = "default", res = fit_default$shared),
  list(
    line_list = "per-event missing", fit = "default",
    res = fit_default[["per-event missing"]]
  ),
  list(
    line_list = "per-event missing", fit = "pmiss by event",
    res = fit_pmiss_event
  ),
  list(
    line_list = "two sites", fit = "default", res = fit_default[["two sites"]]
  ),
  list(line_list = "two sites", fit = "pmiss by site", res = fit_pmiss_site),
  list(
    line_list = "per-event errors", fit = "default",
    res = fit_default[["per-event errors"]]
  ),
  list(
    line_list = "per-event errors", fit = "perror by event",
    res = fit_perror_event
  ),
  list(
    line_list = "near and far errors", fit = "default",
    res = fit_default[["near and far errors"]]
  ),
  list(line_list = "near and far errors", fit = "laplace", res = fit_laplace),
  list(
    line_list = "near and far errors", fit = "uniform + laplace",
    res = fit_mixture
  )
)
fit_levels <- c(
  "default", "pmiss by event", "pmiss by site", "perror by event",
  "laplace", "uniform + laplace"
)
collect <- function(part) {
  out <- fits |>
    map(\(f) {
      x <- f$res[[part]]
      if (is.null(x)) {
        return(NULL)
      }
      return(mutate(x, line_list = f$line_list, fit = f$fit))
    }) |>
    bind_rows() |>
    mutate(
      fit = factor(fit, fit_levels),
      line_list = factor(line_list, names(sims))
    )
  return(out)
}
delay_est <- collect("delays") |>
  pivot_longer(c(mean, sd), names_to = "summary", values_to = "value") |>
  mutate(delay = factor(delay, delay_names))
delay_truth <- true_delays |>
  pivot_longer(c(mean, sd), names_to = "summary", values_to = "value") |>
  mutate(delay = factor(delay, delay_names))
prob_est <- collect("probs") |>
  mutate(event = factor(event, events))
# Posterior median and 90% interval of a vector of draws.
mi <- function(x, digits = 2) {
  q <- round(quantile(x, c(0.5, 0.05, 0.95)), digits)
  return(sprintf("%s (%s to %s)", q[1], q[2], q[3]))
}
# One delay summary of one fit.
dl <- function(l, f, d, s = "mean", digits = 1) {
  x <- delay_est |>
    filter(line_list == l, fit == f, delay == d, summary == s) |>
    pull(value)
  return(mi(x, digits))
}
# One probability of one fit, for one event and optionally one site.
pr <- function(l, f, e, p = "pmiss", s = NULL) {
  x <- prob_est |>
    filter(line_list == l, fit == f, event == e)
  if (!is.null(s)) x <- filter(x, site == s)
  return(mi(x[[p]]))
}
```

## 4 Missing dates

This section shows when the shared `pmiss` is enough. It is enough once
every event has happened, because `pmiss` then cannot move the delays.
When recent events may still be to come, per-event offsets and a
covariate on `pmiss` estimate the rates, but here they changed the
delays little. It looks first at a line list where every event has
happened, then at the estimated probabilities and the delays when recent
events may still be to come.

When every event has happened, an unrecorded date can only be missing.
Each row’s likelihood is then its delays and errors times `pmiss` for
each unrecorded event and `1 - pmiss` for each recorded one, divided by
the probability that at least one date is recorded. The missingness
terms do not depend on the true dates, so `pmiss` cannot move the
delays, `perror` or the imputed dates. So `chronodist` fixes `pmiss`
when no row is censored, unless the formula names it or one of its
offsets. In the per-event missing line list extracted after every event,
the default estimates a mean delay from hospitalisation to death of 10.1
(9.7 to 10.6) days and the per-event fit 10.1 (9.7 to 10.6), against a
truth of 10. So in a retrospective line list the shared default is
enough for the delays, and offsets only add per-event missing rates.

Missingness matters when the line list is cut before every event has
happened. An unrecorded event near the extraction date is then either
missing or not yet happened, and `pmiss` sets the balance between the
two. The rest of this section uses line lists extracted on the last
onset day. The [real-time
article](https://chronodist.epinowcast.org/articles/real-time.md) covers
right censoring and truncation in more depth.

Click to expand for code to plot the missingness estimates

Code

``` r

miss_lists <- c("shared", "per-event missing", "two sites")
miss_truth <- truth_probs |>
  filter(line_list %in% miss_lists) |>
  mutate(
    line_list = factor(line_list, names(sims)), event = factor(event, events)
  )
p_pmiss <- prob_est |>
  filter(line_list %in% miss_lists) |>
  mutate(site = ifelse(is.na(site), "", paste("site", site))) |>
  ggplot(aes(x = pmiss, y = interaction(site, event, sep = " "), colour = fit)) +
  geom_point(
    data = miss_truth |>
      mutate(site = ifelse(is.na(site), "", paste("site", site))),
    aes(x = pmiss, y = interaction(site, event, sep = " ")),
    inherit.aes = FALSE, shape = 4, size = 3
  ) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~line_list, scales = "free_y") +
  scale_y_discrete(limits = rev) +
  labs(x = "Probability a date is missing", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_pmiss
```

![Posterior median and 66% and 95% credible intervals of the probability
that each event's date is missing, by line list and fit. Crosses are the
true values.](figures/missing-and-wrong-dates-pmiss-plot-1.png)

Figure 4.1: Posterior median and 66% and 95% credible intervals of the
probability that each event’s date is missing, by line list and fit.
Crosses are the true values.

Figure [4.1](#fig:pmiss-plot) shows the probability that each event is
missing. In the shared line list the default estimates 0.21 (0.19 to
0.22) against a truth of 0.2. Where events are missing at different
rates, the default puts every event at 0.22 (0.21 to 0.24). The
per-event fit recovers each rate: 0.39 (0.35 to 0.42) for onset (truth
0.4), 0.05 (0.03 to 0.06) for report (0.05), 0.15 (0.12 to 0.18) for
hospitalisation (0.15) and 0.29 (0.25 to 0.33) for death (0.3). With two
sites the default gives 0.23 (0.22 to 0.25), between the two.
`pmiss ~ site` recovers 0.1 (0.09 to 0.12) at site a (truth 0.1) and
0.38 (0.36 to 0.41) at site b (0.4).

Click to expand for code to plot the delays

Code

``` r

plot_delays <- function(lists) {
  p <- delay_est |>
    filter(line_list %in% lists) |>
    ggplot(aes(x = value, y = line_list, colour = fit)) +
    geom_vline(
      data = delay_truth,
      aes(xintercept = value), linetype = "dashed", colour = "grey50"
    ) +
    stat_pointinterval(position = position_dodge(width = 0.6)) +
    facet_wrap(summary ~ delay, scales = "free_x", nrow = 2) +
    scale_y_discrete(limits = rev) +
    labs(x = "Days", y = NULL, colour = NULL) +
    scale_colour_epidist() +
    theme_epidist()
  return(p)
}
p_miss_delays <- plot_delays(miss_lists)
```

Code

``` r

p_miss_delays
```

![Posterior median and 66% and 95% credible intervals of the mean and
standard deviation of each delay, by line list and fit, for the
missingness line lists. The dashed lines are the true
values.](figures/missing-and-wrong-dates-miss-delays-plot-1.png)

Figure 4.2: Posterior median and 66% and 95% credible intervals of the
mean and standard deviation of each delay, by line list and fit, for the
missingness line lists. The dashed lines are the true values.

Figure [4.2](#fig:miss-delays-plot) shows the delays. In the shared line
list the default estimates a mean delay from hospitalisation to death of
10.5 (9.9 to 11.2) days, against a truth of 10. Where events are missing
at different rates, the default estimates 10.8 (10.2 to 11.6) days and
the per-event fit 10.5 (9.9 to 11.2). The shift is small against the
width of either interval, in this one line list. For onset to
hospitalisation they estimate 5.9 (5.6 to 6.2) and 6 (5.7 to 6.3) days,
against a truth of 6. With two sites the default estimates 10 (9.4 to
10.6) days from hospitalisation to death and `pmiss ~ site` 10 (9.4 to
10.7).

## 5 Wrong dates

This section shows when the default error model misleads. When wrong
dates fall near the true date, uniform errors miss most of them and
widen the delays. A uniform and Laplace mixture recovers the error rate
and the delays. A per-event offset finds an event that is wrong more
often, with little change to the delays.

Click to expand for code to plot the error estimates

Code

``` r

err_lists <- c("per-event errors", "near and far errors")
err_truth <- truth_probs |>
  filter(line_list %in% err_lists) |>
  mutate(
    line_list = factor(line_list, names(sims)), event = factor(event, events)
  )
p_perror <- prob_est |>
  filter(line_list %in% err_lists) |>
  ggplot(aes(x = perror, y = event, colour = fit)) +
  geom_point(
    data = err_truth, aes(x = perror, y = event),
    inherit.aes = FALSE, shape = 4, size = 3
  ) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~line_list, scales = "free_x") +
  scale_y_discrete(limits = rev) +
  labs(x = "Probability a date is wrong", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
p_err_delays <- plot_delays(err_lists)
kernel <- collect("kernel")
```

Code

``` r

p_perror
```

![Posterior median and 66% and 95% credible intervals of the probability
that each event's date is wrong, by line list and fit. Crosses are the
true values.](figures/missing-and-wrong-dates-perror-plot-1.png)

Figure 5.1: Posterior median and 66% and 95% credible intervals of the
probability that each event’s date is wrong, by line list and fit.
Crosses are the true values.

Figure [5.1](#fig:perror-plot) shows the probability that each event’s
date is wrong. Where onset is wrong more often, the default puts every
event at 0.08 (0.07 to 0.09). `perroronset ~ 1` gives onset 0.21 (0.18
to 0.24) (truth 0.2) and the other events 0.02 (0.02 to 0.03) (0.02). In
the line list with dates near and far from the truth, the uniform
default estimates 0.04 (0.03 to 0.05) against a truth of 0.15. The
mixture estimates 0.13 (0.09 to 0.19), and the Laplace kernel alone 0.1
(0.08 to 0.13).

The mixture puts 0.78 (0.68 to 0.85) of wrong dates near the true date,
against a truth of 0.7, with a kernel scale of 2.45 (1.72 to 3.63) days
against 2. The Laplace kernel alone has a scale of 11.67 (7.51 to 18.81)
days, as it must also explain the dates that are far off.

Code

``` r

p_err_delays
```

![Posterior median and 66% and 95% credible intervals of the mean and
standard deviation of each delay, by line list and fit, for the error
line lists. The dashed lines are the true
values.](figures/missing-and-wrong-dates-err-delays-plot-1.png)

Figure 5.2: Posterior median and 66% and 95% credible intervals of the
mean and standard deviation of each delay, by line list and fit, for the
error line lists. The dashed lines are the true values.

Figure [5.2](#fig:err-delays-plot) shows the delays. Where onset is
wrong more often, the default estimates a mean delay from onset to
report of 4 (3.8 to 4.3) days and the per-event fit 4.1 (3.8 to 4.3),
against a truth of 4. With dates near the truth, the uniform default
estimates a standard deviation from onset to report of 2.6 (2.2 to 3)
days, against a truth of 2. The mixture estimates 1.9 (1.6 to 2.2) days
and the Laplace kernel alone 2 (1.8 to 2.4). For hospitalisation to
death the uniform default estimates 5.3 (4.7 to 6) days, the mixture 5.1
(4.4 to 5.8) and the Laplace kernel 6.2 (5.3 to 7.3), against a truth of
5.

## 6 Cost

This section shows that the error kernels are the costly choice.

| Line list           | Fit               | Seconds | Max Rhat | Min bulk ESS |
|:--------------------|:------------------|--------:|---------:|-------------:|
| shared              | default           |     137 |    1.005 |         3284 |
| per-event missing   | default           |     122 |    1.002 |         2777 |
| per-event missing   | pmiss by event    |     124 |    1.004 |         2159 |
| two sites           | default           |     115 |    1.012 |         3101 |
| two sites           | pmiss by site     |     126 |    1.003 |         2404 |
| per-event errors    | default           |     138 |    1.009 |         3167 |
| per-event errors    | perror by event   |     147 |    1.002 |         1871 |
| near and far errors | default           |     123 |    1.005 |         2830 |
| near and far errors | laplace           |     657 |    1.005 |         2291 |
| near and far errors | uniform + laplace |     736 |    1.010 |         1549 |

Table 6.1: Sampling time with two chains in parallel, and convergence,
by line list and fit. {.table}

Table [6.1](#tab:cost) shows the time each fit took. Each is a single
run, and the default alone took from 115 to 138 seconds on different
line lists, so only large differences say something. On the same line
list the error kernels took 5.3 and 6.0 times as long as the uniform
default: 657 seconds for the Laplace kernel and 736 for the mixture,
against 123.

## 7 Summary

- The shared default is enough for the delays when every event has
  happened by the extraction date, as `pmiss` then does not affect them.
- It is also enough when events are missing at similar rates.
- When events are missing at different rates and the line list is
  recent, free an offset for each event that differs, such as
  `pmisshosp ~ 1`, to estimate each event’s rate. In this line list it
  moved the delays little.
- When missingness differs by a known group, give `pmiss` a formula,
  such as `pmiss ~ site`.
- A shared `perror` is enough when wrong dates are uniform, even if one
  event is wrong more often.
- When wrong dates fall near the true date, use
  `chronodist_family(error = c("uniform", "laplace"))`. A kernel alone
  has no room for dates that are far off.
