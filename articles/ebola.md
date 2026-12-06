# Ebola: comparing chronodist with chronofix

## 1 Introduction

This article fits `chronodist` and
[chronofix](https://epic-ic.github.io/chronofix/) to the West African
Ebola line list analysed in
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis).

### 1.1 What are we going to do in this article

1.  Load 500 cases from the line list.
2.  Fit `chronodist` with its defaults.
3.  Fit `chronodist` adapted to the defaults of `chronofix`, as our
    approximation of `chronofix`.
4.  Fit `chronofix` with the settings of chronofix-analysis, for its own
    estimates.
5.  Compare delays, flagged dates, imputed onsets and speed, then fit
    delays over time and by country.

### 1.2 What you will learn

- The three fits agree on most delays. For community deaths,
  `chronodist` puts the mean onset to outcome report at 12 days (90%
  interval 9 to 17) in both its fits, against 16 (10 to 27) in
  `chronofix`, because it treats delays over 60 days as errors.
- On this line list the root prior barely moves imputed onsets. On
  average they fall 3.3 to 3.9 days before the first recorded date in
  all three fits.
- The `chronodist` approximation of `chronofix` is the fastest, with 19
  to 173 times the ESS per second of `chronofix`. The default root curve
  costs more but still gives 1 to 7 times.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://samabbott.co.uk/chronodist/articles/chronodist.md) and
[chronodist and
chronofix](https://samabbott.co.uk/chronodist/articles/chronofix.md).

### 1.4 Packages used in this article

We use `chronodist`, `chronofix`
(`remotes::install_github("epic-ic/chronofix")`), CmdStan, `brms`,
`dplyr`, `tidyr`, `purrr`, `ggplot2` and `tidybayes`.

Code

``` r

library(chronodist)
library(brms)
library(dplyr)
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
ebola <- utils::read.csv(url) |>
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
  rows <- split(seq_len(nrow(ebola)), ebola$pathway) |>
    purrr::map(\(i) {
      return(i[sample.int(length(i), round(n * length(i) / nrow(ebola)))])
    }) |>
    unlist()
  return(slice(ebola, sort(rows)))
}
cases <- sample_cases(500)
```

We use 500 of the 7439 cases, as fitting `chronofix` to all of them
takes hours.

## 3 Model

chronofix-analysis gives each pathway its own copy of every delay.
`chronodist` defines each delay once and puts pathway differences in the
formula.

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
formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1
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

- *chronodist, defaults*: a smooth curve over calendar time as the prior
  on each onset date, and wrong dates over the default range;
- *chronodist, approximating chronofix*: `chronodist` adapted to the
  defaults of `chronofix`, with a flat prior on onset dates and wrong
  dates from 15 days before the earliest date;
- *chronofix*: `chronofix` itself, with the settings of
  chronofix-analysis.

The second fit is our approximation of `chronofix`, not `chronofix`
itself. `chronodist` sums over true dates rather than sampling them, and
truncates delays at `max_delay`. Both `chronodist` fits use
`obs_time = Inf`, which turns off right truncation, so an unrecorded
date is missing. `chronofix` does not model right truncation either.
Both also use the pathway formulas above in place of the separate delays
per pathway of chronofix-analysis. Each runs two chains in parallel.

Click to expand for code to fit chronofix

Code

``` r

# Earliest recorded date of each case.
first_recorded <- function(cases, cols = events) {
  return(purrr::reduce(select(cases, all_of(cols)), pmin, na.rm = TRUE))
}

fit_chronofix <- function(cases) {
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
    distribution = "gamma", stringsAsFactors = FALSE
  )
  control <- chronofix::chronofix_mcmc_control(
    n_steps = 6000, burnin = 2000, thinning_factor = 8, date_buffer = 15,
    n_chains = 2, parallel = TRUE, n_workers = 2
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
  attr(fit, "seconds") <- as.numeric(
    difftime(Sys.time(), started, units = "secs")
  )
  return(fit)
}
```

Code

``` r

fit_chronodist <- function(cases, ...) {
  model_data <- as_epidist_chronodist_model(
    cases, delays,
    pathway = "pathway", obs_time = Inf, max_delay = 60, id = "row_id",
    ...
  )
  fit <- epidist::epidist(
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
  "chronodist, defaults" = fit_chronodist(cases),
  "chronodist, approximating chronofix" = fit_chronodist(
    cases,
    primary = "uniform",
    date_min = min(first_recorded(cases), na.rm = TRUE) - 15
  ),
  chronofix = fit_chronofix(cases)
)
```

## 4 Delay estimates

Click to expand for code to plot the delays

Code

``` r

p_delays <- draws |>
  tidyr::pivot_longer(
    c(mean, sd),
    names_to = "summary", values_to = "value"
  ) |>
  mutate(summary = if_else(summary == "mean", "Mean", "Standard deviation")) |>
  ggplot(aes(x = value, y = label(pathway), colour = model)) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_grid(
    rows = vars(label(delay)), cols = vars(summary),
    scales = "free", space = "free_y"
  ) +
  scale_y_discrete(limits = rev) +
  labs(x = "Delay (days)", y = NULL, colour = NULL) +
  epidist::scale_colour_epidist() +
  epidist::theme_epidist()
```

Code

``` r

p_delays
```

![plot of chunk delay-plot](figures/ebola-delay-plot-1.png)

plot of chunk delay-plot

The figure shows the posterior median and 66% and 95% intervals of each
delay’s mean and standard deviation. The fits differ most for onset to
outcome report in community deaths, where some recorded delays are
several months long. `chronodist` truncates delays at 60 days, so it
explains these as errors, while `chronofix` lengthens the delay. The
posterior median and 90% interval of the mean of this delay are 12 (9 to
17) days with the defaults, 12 (9 to 17) in our approximation of
`chronofix` and 16 (10 to 27) in `chronofix`. The median probability
that a recorded date is wrong is 0.015, 0.016 and 0.014 in the three
fits. With `obs_time = Inf` an unrecorded date is missing. The default
fit puts the median probability that each event is unrecorded at 0.043
onset, 0.24 hospitalisation, 0.094 case report, 0.22 outcome report.
`chronofix` does not model missingness.

## 5 Flagged errors and imputed onsets

Each fit gives the posterior probability that each recorded date is
wrong.

Click to expand for code to plot the flagged dates

Code

``` r

cf_error <- rowMeans(
  fits$chronofix$augmented_data$error_indicators,
  dims = 2
)
flags <- purrr::map(fits[1:2], \(f) {
  out <- chronodist_dates(f, attr(f, "data"), ndraws = 200) |>
    filter(!is.na(recorded)) |>
    transmute(
      event, p_error,
      p_error_cf = cf_error[cbind(as.character(id), event)]
    )
  return(out)
}) |>
  bind_rows(.id = "model")
p_flags <- ggplot(flags, aes(x = p_error_cf, y = p_error, colour = model)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.4) +
  facet_wrap(~ label(event), nrow = 1) +
  coord_equal() +
  labs(x = "P(error), chronofix", y = "P(error), chronodist", colour = NULL) +
  epidist::scale_colour_epidist() +
  epidist::theme_epidist()
```

Code

``` r

p_flags
```

![plot of chunk flags-plot](figures/ebola-flags-plot-1.png)

plot of chunk flags-plot

At a probability of at least 0.5, the fits flag 22, 23 and 17 of 1643
recorded dates.

The next figure shows, for each case with no onset date, the posterior
mean of its imputed onset over draws, as days before the case’s first
recorded date.

Click to expand for code to plot the imputed onsets

Code

``` r

no_onset <- cases |>
  mutate(first = first_recorded(cases, events[-1])) |>
  filter(is.na(onset)) |>
  select(row_id, first)
cf_onset <- fits$chronofix$augmented_data$estimated_dates[
  as.character(no_onset$row_id), "onset",
]
cd_onset <- purrr::map(fits[1:2], \(f) {
  out <- chronodist_date_draws(f, attr(f, "data"), ndraws = 200) |>
    filter(event == "onset", is.na(recorded)) |>
    summarise(onset = mean(as.numeric(date)), .by = id) |>
    transmute(row_id = as.integer(id), onset)
  return(out)
})
imputed <- c(
  list(chronofix = data.frame(
    row_id = no_onset$row_id, onset = rowMeans(cf_onset)
  )),
  cd_onset
) |>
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
  epidist::scale_colour_epidist() +
  epidist::theme_epidist()
```

Code

``` r

p_onset
```

![plot of chunk onset-plot](figures/ebola-onset-plot-1.png)

plot of chunk onset-plot

On average the imputed onset falls 3.9, 3.7 and 3.3 days before the
first recorded date. The flat prior assumes onsets are as likely on
every day, while the root curve follows the rise and fall of the
epidemic. The [growth-rate
article](https://samabbott.co.uk/chronodist/articles/growth-rates.md)
shows on simulated data that a flat prior, in `chronodist` and in
`chronofix`, places onsets too early while incidence grows. It also
shows `chronofix` placing them too late while incidence falls. For the
limits of the root curve, see the [model
vignette](https://samabbott.co.uk/chronodist/articles/model.html#root-limitations).

## 6 Speed

We measure speed as the smallest bulk effective sample size (ESS) of the
delay parameters, divided by the wall time of sampling with two chains
in parallel, warm-up included. For `chronodist` this leaves out
compiling the model. We fit all three to 250, 500, 1000, and 2000 cases.

Code

``` r

scaling <- purrr::map(c(250, 1000, 2000), \(n) {
  sampled <- sample_cases(n)
  fits <- list(
    "chronodist, defaults" = fit_chronodist(sampled),
    "chronodist, approximating chronofix" = fit_chronodist(
      sampled,
      primary = "uniform",
      date_min = min(first_recorded(sampled), na.rm = TRUE) - 15
    ),
    chronofix = fit_chronofix(sampled)
  )
  return(list(n = nrow(sampled), fits = fits))
})
```

Click to expand for code to measure speed and plot it

Code

``` r

ess_per_second <- function(fit) {
  if (inherits(fit, "chronofix_mcmc_samples")) {
    pars <- t(fit$pars)
    pars <- pars[, grepl("^delay[0-9]+_(mean|shape)$", colnames(pars))]
    # Draws of both chains, one after the other.
    ess <- apply(pars, 2, \(x) posterior::ess_bulk(matrix(x, ncol = 2)))
  } else {
    d <- posterior::as_draws_df(fit)
    ess <- posterior::summarise_draws(
      posterior::subset_draws(d, "^b_(mu|shape)", regex = TRUE),
      "ess_bulk"
    )$ess_bulk
  }
  return(min(ess) / attr(fit, "seconds"))
}
speed <- c(list(list(n = nrow(cases), fits = fits)), scaling) |>
  purrr::map(\(s) {
    return(data.frame(
      model = names(s$fits), n = s$n,
      seconds = purrr::map_dbl(s$fits, attr, "seconds"),
      ess_per_s = purrr::map_dbl(s$fits, ess_per_second)
    ))
  }) |>
  bind_rows()
speed_long <- speed |>
  tidyr::pivot_longer(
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
  geom_line() +
  geom_point() +
  scale_x_log10() +
  scale_y_log10() +
  facet_wrap(~what, scales = "free_y") +
  labs(x = "Cases in the line list", y = NULL, colour = NULL) +
  epidist::scale_colour_epidist() +
  epidist::theme_epidist()
```

Code

``` r

p_speed
```

![plot of chunk scaling-plot](figures/ebola-scaling-plot-1.png)

plot of chunk scaling-plot

With 500 cases the fits took 185, 13 and 440 seconds. Across these sizes
the default `chronodist` gave 1 to 7 times the ESS per second of
`chronofix`, and our approximation of `chronofix` 19 to 173 times. The
two `chronodist` fits to 500 cases had a largest R-hat of 1.011 and 0
divergent transitions. `chronofix` updates every case’s dates at each
step, so its cost grows with the number of cases. `chronodist` sums over
the dates of each unique pattern of recorded dates, and the number of
patterns grows more slowly. The gain has more than one source.
`chronofix` uses Gibbs and Metropolis-Hastings updates written in R.
`chronodist` uses the No-U-Turn sampler in compiled Stan code, which
usually gives more effective samples per step. We have not separated the
two, but we expect most of the gain comes from summing out the dates.

## 7 Delays over time and by country

Any delay parameter takes a `brms` formula. Here the log mean of onset
to hospitalisation has a smooth over time and an effect for each
country, as in the `epidist` [Ebola
vignette](https://epidist.epinowcast.org/articles/ebola.html). Time is
the two-month period of each case’s first recorded date. Each distinct
value of a covariate adds a set of delay distributions to compute, so
coarse periods keep the fit fast.

Code

``` r

# Two-month periods keep the number of delay strata small.
recorded <- first_recorded(cases)
cov_cases <- cases |>
  mutate(
    period = as.numeric(recorded - min(recorded)) %/% 56,
    country = factor(country)
  )
cov_formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome + country + s(period, k = 4), shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1
)
# Country effects are contrasts with Guinea, so centre them on no change.
cov_prior <- c(prior, prior(normal(0, 0.5),
  class = "b", dpar = "muhosp", coef = "countryLiberia"
), prior(normal(0, 0.5),
  class = "b", dpar = "muhosp", coef = "countrySierraLeone"
))
cov_data <- as_epidist_chronodist_model(
  cov_cases, delays,
  pathway = "pathway", obs_time = Inf, max_delay = 60, id = "row_id"
)
cov_fit <- epidist::epidist(
  cov_data,
  formula = cov_formula, family = Gamma(link = "log"), prior = cov_prior,
  backend = "cmdstanr", chains = 2, cores = 2, iter = 1000, seed = 1,
  refresh = 0, silent = 2
)
```

Click to expand for code to plot the delays over time

Code

``` r

periods <- seq(0, max(cov_cases$period))
countries <- levels(cov_cases$country)
nd <- cov_data |>
  filter(pathway == "hospitalised-alive") |>
  slice(rep(1, length(periods) * length(countries))) |>
  mutate(
    period = rep(periods, length(countries)),
    country = factor(rep(countries, each = length(periods)), countries)
  )
dd <- chronodist_delay_draws(cov_fit, newdata = nd, ndraws = 200) |>
  filter(delay == "onset to hospitalisation") |>
  mutate(date = min(recorded) + 56 * period)
p_covariates <- ggplot(
  dd, aes(x = date, y = mean, fill = country, colour = country)
) +
  stat_lineribbon(.width = 0.9, alpha = 0.3) +
  labs(
    x = "Start of two-month period of first recorded date",
    y = "Mean onset to hospitalisation (days)", fill = NULL, colour = NULL
  ) +
  epidist::scale_colour_epidist() +
  epidist::theme_epidist()
```

Code

``` r

p_covariates
```

![plot of chunk covariates-plot](figures/ebola-covariates-plot-1.png)

plot of chunk covariates-plot

The figure shows the mean delay for hospitalised cases who survived,
with its 90% interval. The fit had a largest R-hat of 1.009 and 2
divergent transitions. The same `brms` formulas work in `chronodist` as
in `epidist`.

## 8 Going further

- The `epidist` [Ebola
  vignette](https://epidist.epinowcast.org/articles/ebola.html) for more
  on covariates such as sex and location, and delays that change over
  time.
- [chronodist and
  chronofix](https://samabbott.co.uk/chronodist/articles/chronofix.md)
  for how the two models differ.
- The [real-time
  article](https://samabbott.co.uk/chronodist/articles/real-time.md) for
  fits to the data available at each date, with right truncation.
- The [growth-rate
  article](https://samabbott.co.uk/chronodist/articles/growth-rates.md)
  for a flat prior on onset dates against the default curve.
- The [model
  vignette](https://samabbott.co.uk/chronodist/articles/model.md) for
  the likelihood.
- The `epidist` [FAQ](https://epidist.epinowcast.org/articles/faq.html)
  and [approximate inference
  vignette](https://epidist.epinowcast.org/articles/approx-inference.html)
  for fitting questions and faster fits.

## 9 Acknowledgements

The data are from Garske et al. (2017), the WHO Ebola Response Team and
the ministries of health of Guinea, Liberia and Sierra Leone who
collected them. The data selection, model structure and `chronofix`
settings are those of
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis) (MIT
licence) and [chronofix](https://github.com/epic-ic/chronofix) by Ed
Knock and Rebecca Nash.

## 10 References

- Garske T, et al. (2017). Heterogeneities in the case fatality ratio in
  the West African Ebola outbreak 2013-2016. *Philosophical Transactions
  of the Royal Society B* 372: 20160308.
  [doi:10.1098/rstb.2016.0308](https://doi.org/10.1098/rstb.2016.0308).
