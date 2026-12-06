# Real-time delays: Ebola partway through the epidemic

During an outbreak some events have not happened yet when a line list is
extracted. A fit that ignores this sees only the delays that have
already ended, so it estimates them too short. This is right truncation.
Given the date the line list was extracted, `obs_time`, `chronodist`
treats an unrecorded date as either missing or not yet happened, for
every delay at once. The `epidist` [getting started
vignette](https://epidist.epinowcast.org/articles/epidist.html) explains
right truncation for a single delay.

This article cuts the West African Ebola line list of the [Ebola
article](https://samabbott.co.uk/chronodist/articles/ebola.md) at
several dates. It fits each cut in real time and asks how well the
estimates recover those from the final data.

Code

``` r

library(chronodist)
library(brms)
library(ggplot2)
library(tidybayes)
```

## 1 Data

The line list is the supplementary data of Garske et al. (2017),
filtered as in
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis).

Code

``` r

url <- file.path(
  "https://raw.githubusercontent.com/epic-ic/chronofix-analysis",
  "3c1317d859772a83b46045efc48c47d153bdb808", "src", "ebola_fit",
  "rstb20160308supp1.csv"
)
raw <- read.csv(url)
raw <- subset(
  raw,
  EpiCaseDef == "confirmed" & !is.na(FinalStatus) & !retrospective &
    !is.na(HospitalizedEver)
)
hosp <- ifelse(raw$HospitalizedEver == "Yes", "hospitalised", "community")
outcome <- ifelse(raw$FinalStatus == "Dead", "dead", "alive")
ebola <- data.frame(
  stringsAsFactors = FALSE,
  pathway = paste(hosp, outcome, sep = "-"),
  outcome = outcome,
  onset = as.Date(raw$DateOnset),
  case_report = as.Date(raw$DateReport),
  hospitalisation = as.Date(raw$DateHospitalCurrentAdmit),
  outcome_report = as.Date(raw$DateOutcomeComp)
)
ebola$outcome_report[ebola$pathway == "community-alive"] <- NA
events <- c("onset", "case_report", "hospitalisation", "outcome_report")
```

We keep cases whose first recorded date is before December 2014 and
sample 500 of them. Each case’s month counts four-week blocks from the
first recorded date in the sample.

Code

``` r

first <- do.call(pmin, c(unname(as.list(ebola[events])), na.rm = TRUE))
ebola$first <- first
ebola <- ebola[!is.na(first) & first < as.Date("2014-12-01"), ]
set.seed(20161208)
ebola <- ebola[sort(sample.int(nrow(ebola), 500)), ]
start <- min(ebola$first)
ebola$month <- as.numeric(ebola$first - start) %/% 28
```

To see the line list as it stood on a given date, we remove every date
after it and drop cases with no date left.

Code

``` r

cut_linelist <- function(data, cut) {
  for (e in events) data[[e]][data[[e]] > cut] <- NA
  return(data[rowSums(!is.na(data[events])) > 0, ])
}
cuts <- as.Date(c("2014-09-01", "2014-10-01", "2014-11-01"))
sapply(cuts, function(cut) nrow(cut_linelist(ebola, cut)))
#> [1] 196 298 411
```

## 2 Models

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

Code

``` r

delay_formula <- function(muhosp) {
  return(bf(
    mu ~ 0 + pathway, shape ~ 0 + pathway,
    muhosp, shapehosp ~ 0 + outcome,
    muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
    mudeath ~ 1, shapedeath ~ 1,
    perror ~ 1
  ))
}
static <- delay_formula(muhosp ~ 0 + outcome)
monthly <- delay_formula(muhosp ~ 0 + outcome + s(month, k = 4))
prior <- c(
  prior(normal(2, 1), class = "b"),
  prior(normal(1, 1), class = "b", dpar = "shape"),
  prior(normal(2, 1), class = "b", dpar = "muhosp"),
  prior(normal(1, 1), class = "b", dpar = "shapehosp"),
  prior(normal(2, 1), class = "b", dpar = "muoutcome"),
  prior(normal(1, 1), class = "b", dpar = "shapeoutcome")
)
```

## 3 Fits

Each model is fitted in real time to each cut, with `obs_time` set to
the cut date. The reference is a retrospective fit to the final data of
the same cases, with `obs_time = NULL`.

Code

``` r

fit_cd <- function(data, formula) {
  return(epidist::epidist(
    data,
    formula = formula, family = Gamma(link = "log"), prior = prior,
    backend = "cmdstanr", chains = 2, cores = 2, warmup = 500,
    iter = 1000, seed = 101, refresh = 0
  ))
}
fits <- list()
for (model in c("static", "monthly")) {
  formula <- if (model == "static") static else monthly
  for (i in seq_along(cuts)) {
    data <- as_epidist_chronodist_model(
      cut_linelist(ebola, cuts[i]), delays,
      pathway = "pathway", obs_time = cuts[i], max_delay = 60
    )
    fits[[length(fits) + 1]] <- list(
      model = model, cut = cuts[i], fit = fit_cd(data, formula)
    )
  }
  data <- as_epidist_chronodist_model(
    ebola, delays,
    pathway = "pathway", max_delay = 60
  )
  fits[[length(fits) + 1]] <- list(
    model = model, cut = NA, fit = fit_cd(data, formula)
  )
}
#> Running MCMC with 2 parallel chains...
#>
#> Chain 1 finished in 208.6 seconds.
#> Chain 2 finished in 210.6 seconds.
#>
#> Both chains finished successfully.
#> Mean chain execution time: 209.6 seconds.
#> Total execution time: 210.9 seconds.
#> Running MCMC with 2 parallel chains...
#>
#> Chain 2 finished in 356.2 seconds.
#> Chain 1 finished in 455.4 seconds.
#>
#> Both chains finished successfully.
#> Mean chain execution time: 405.8 seconds.
#> Total execution time: 455.7 seconds.
#> Running MCMC with 2 parallel chains...
#>
#> Chain 2 finished in 670.4 seconds.
#> Chain 1 finished in 815.2 seconds.
#>
#> Both chains finished successfully.
#> Mean chain execution time: 742.8 seconds.
#> Total execution time: 815.6 seconds.
#> Running MCMC with 2 parallel chains...
#>
#> Chain 2 finished in 568.2 seconds.
#> Chain 1 finished in 633.4 seconds.
#>
#> Both chains finished successfully.
#> Mean chain execution time: 600.8 seconds.
#> Total execution time: 633.7 seconds.
#> Running MCMC with 2 parallel chains...
#>
#> Chain 1 finished in 545.5 seconds.
#> Chain 2 finished in 546.5 seconds.
#>
#> Both chains finished successfully.
#> Mean chain execution time: 546.0 seconds.
#> Total execution time: 546.9 seconds.
#> Running MCMC with 2 parallel chains...
#>
#> Chain 1 finished in 860.2 seconds.
#> Chain 2 finished in 871.1 seconds.
#>
#> Both chains finished successfully.
#> Mean chain execution time: 865.6 seconds.
#> Total execution time: 871.6 seconds.
#> Running MCMC with 2 parallel chains...
#>
#> Chain 2 finished in 1090.0 seconds.
#> Chain 1 finished in 1098.5 seconds.
#>
#> Both chains finished successfully.
#> Mean chain execution time: 1094.2 seconds.
#> Total execution time: 1099.0 seconds.
#> Running MCMC with 2 parallel chains...
#>
#> Chain 1 finished in 887.6 seconds.
#> Chain 2 finished in 993.4 seconds.
#>
#> Both chains finished successfully.
#> Mean chain execution time: 940.5 seconds.
#> Total execution time: 993.8 seconds.
```

## 4 Real-time against retrospective estimates

For each fit we take the mean of each delay for a case with a first date
in the week before each cut. We show hospitalised survivors for the
first three delays and community deaths for onset to outcome report.

Code

``` r

estimates <- function(fit, cut) {
  shown <- c("hospitalised-alive", "community-dead")
  rows <- fit$data[match(shown, fit$data$pathway), ]
  rows <- rows[rep(1:2, length(cuts)), ]
  rows$cut <- rep(cuts, each = 2)
  rows$month <- as.numeric(rows$cut - 7 - start) %/% 28
  dd <- chronodist_delay_draws(fit, newdata = rows, ndraws = 400)
  dd$cut <- rows$cut[dd$.row]
  shown <- ifelse(
    dd$delay == "onset to outcome_report", "community-dead",
    "hospitalised-alive"
  )
  dd <- dd[dd$pathway == shown, c(".draw", "delay", "cut", "mean")]
  if (!is.na(cut)) dd <- dd[dd$cut == cut, ]
  return(dd)
}
draws <- do.call(rbind, lapply(fits, function(f) {
  dd <- estimates(f$fit, f$cut)
  dd$model <- f$model
  dd$fit <- if (is.na(f$cut)) "retrospective" else "real time"
  return(dd)
}))
draws$delay <- sub("_", " ", draws$delay, fixed = TRUE)
draws$delay <- paste0(
  toupper(substring(draws$delay, 1, 1)), substring(draws$delay, 2)
)
draws$model <- factor(
  draws$model,
  levels = c("static", "monthly"),
  labels = c("Static delays", "Delays varying by month")
)
```

Code

``` r

ref <- draws |>
  subset(fit == "retrospective") |>
  dplyr::group_by(model, delay, cut) |>
  median_qi(mean)
ggplot(subset(draws, fit == "real time"), aes(x = cut, y = mean)) +
  geom_ribbon(
    data = ref, aes(ymin = .lower, ymax = .upper),
    fill = "grey80", alpha = 0.5
  ) +
  geom_line(data = ref, linetype = "dashed") +
  stat_pointinterval(colour = "#00BA38") +
  facet_grid(
    delay ~ model,
    scales = "free_y", labeller = label_wrap_gen(20)
  ) +
  labs(x = "Cut date", y = "Mean delay (days)") +
  theme_minimal()
```

![plot of chunk recovery](figures/real-time-recovery-1.png)

plot of chunk recovery

The points are the real-time estimates, with 66% and 95% intervals. The
dashed line and band are the retrospective estimate, with a 95%
interval.

At the last cut the retrospective median is inside the real-time 95%
interval for 6 of 8 delays across the two models.
