# Ebola: comparing chronodist with chronofix

This article fits `chronodist` to the West African Ebola line list that
the authors of [chronofix](https://epic-ic.github.io/chronofix/)
analysed in
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis). It
is for readers who know `chronofix` and want to see how the two packages
compare on the same data. It compares delay estimates, the dates each
package flags as errors and run time. It then fits the line list as it
stood partway through the epidemic, and lets one delay vary over time.
Readers new to delay estimation should start with the `epidist` [getting
started vignette](https://epidist.epinowcast.org/articles/epidist.html).
The `epidist` [Ebola
vignette](https://epidist.epinowcast.org/articles/ebola.html) shows a
single delay fitted to a related line list from Sierra Leone.

The fits take too long to run when the site is built. They are run by
the scripts in `data-raw/` of the package source, and this article loads
a small file of their results. To run the code below you need `ggplot2`
and `tidybayes`.

``` r

library(ggplot2)
library(tidybayes)
```

``` r

res <- readRDS("ebola-results.rds")
meta <- res$meta
```

The results hold posterior draws of each delay’s mean, the timings and
the error probability of each recorded date.

## Data

The line list is the supplementary data of Garske et al. (2017),
“Heterogeneities in the case fatality ratio in the West African Ebola
outbreak 2013-2016”, *Philosophical Transactions of the Royal Society B*
372: 20160308
([doi:10.1098/rstb.2016.0308](https://doi.org/10.1098/rstb.2016.0308)).
It was compiled by the WHO Ebola Response Team from cases reported by
the ministries of health of Guinea, Liberia and Sierra Leone.
`chronodist` does not ship the data. `data-raw/ebola-data.R` downloads
it from chronofix-analysis at a fixed commit and filters it as
chronofix-analysis does. This keeps confirmed, non-retrospective cases
with a known outcome and hospitalisation status, 7439 cases in total.

Each case has up to four dates: symptom onset, case report,
hospitalisation and outcome report. Cases follow one of four *pathways*,
the sequences of events a case can have: community or hospitalised,
alive or dead. Community cases have no hospitalisation date and
community survivors have no outcome report.

The comparison uses a random sample of 500 cases, drawn within pathway
(391 unique date patterns after aggregation). Both packages are fitted
to the same sample.

## Models

chronofix-analysis gives each pathway its own copy of every delay, all
gamma distributed, and one probability that a recorded date is wrong.
`chronodist` defines each delay once and lists the pathways it applies
to.

``` r

hosp <- c("hospitalised-alive", "hospitalised-dead")
delays <- chronodist_delays(
  from = c("onset", "onset", "hospitalisation", "onset"),
  to = c("case_report", "hospitalisation", "outcome_report", "outcome_report"),
  pathway = list(
    c("community-alive", "community-dead", hosp), hosp, hosp,
    "community-dead"
  ),
  family = "gamma",
  name = c("report", "hosp", "outcome", "death")
)
```

Four delay definitions cover the nine group-specific delays of
chronofix-analysis.

Differences between pathways go in the formulas of each delay’s
parameters.

``` r

formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1
)
```

`~ 0 + pathway` gives every pathway its own mean and shape, as
`chronofix` does. The hospital delays only apply to hospitalised cases,
so for them the pathway reduces to the outcome.

The two packages fit the same observation model in different ways.
`chronofix` is a *data augmentation* method: it treats every case’s true
event dates and whether each recorded date is wrong as unknowns and
samples them alongside the delay parameters. It updates the true dates
and error indicators by Metropolis-Hastings and the delay parameters and
error probability by Gibbs and Metropolis-Hastings steps. This extends
the latent variable approach of Ward et al. (2022), which `epidist`
implements as its [latent
model](https://epidist.epinowcast.org/articles/model.html#the-latent-model)
([`epidist::as_epidist_latent_model()`](https://epidist.epinowcast.org/reference/as_epidist_latent_model.html)).
`chronodist` instead sums the true dates and error indicators out of the
likelihood on a daily grid, as the `epidist` [marginal
model](https://epidist.epinowcast.org/articles/model.html#the-marginal-model)
does for a single delay, and samples only the model parameters with
Hamiltonian Monte Carlo through `brms`. Cases with the same date pattern
then share one likelihood evaluation.

Other differences are smaller.

- `chronodist` uses the double censored daily delay distributions of
  [primarycensored](https://primarycensored.epinowcast.org/), truncated
  at 60 days. `chronofix` uses continuous delays with no upper limit.
- The comparison fits are retrospective (`type = "retrospective"`), as
  in `chronofix`. Unrecorded dates are treated as missing at random.
- chronofix-analysis puts gamma priors on each delay’s mean and shape.
  `chronodist` uses normal priors on the log mean (`normal(2, 1)`) and
  log shape (`normal(1, 1)`). The `epidist`
  [FAQ](https://epidist.epinowcast.org/articles/faq.html) discusses
  prior choice.

## Delay estimates

``` r

full <- subset(res$draws, fit == "full" & delay != "error probability")
ggplot(full, aes(x = mean, y = pathway, colour = model)) +
  stat_pointinterval(position = position_dodge(width = 0.5)) +
  facet_wrap(~delay, ncol = 1, scales = "free") +
  scale_y_discrete(limits = rev) +
  labs(x = "Mean delay (days)", y = NULL, colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](ebola_files/figure-html/delay-plot-1.png)

The figure shows the posterior median and 66% and 95% intervals of each
delay’s mean, by pathway, from each package.

``` r

summ <- full |>
  dplyr::group_by(model, delay, pathway) |>
  median_qi(mean)
wide <- tidyr::pivot_wider(
  summ[c("model", "delay", "pathway", "mean", ".lower", ".upper")],
  names_from = model, values_from = c(mean, .lower, .upper)
)
fmt <- function(m) {
  return(sprintf(
    "%.1f (%.1f, %.1f)", wide[[paste0("mean_", m)]],
    wide[[paste0(".lower_", m)]], wide[[paste0(".upper_", m)]]
  ))
}
knitr::kable(
  data.frame(
    Delay = wide$delay, Pathway = wide$pathway,
    chronodist = fmt("chronodist"), chronofix = fmt("chronofix")
  ),
  caption = "Posterior median (95% interval) of each delay's mean in days."
)
```

| Delay | Pathway | chronodist | chronofix |
|:---|:---|:---|:---|
| hospitalisation to outcome_report | hospitalised-alive | 13.7 (12.6, 14.8) | 13.8 (12.5, 14.9) |
| hospitalisation to outcome_report | hospitalised-dead | 7.7 (6.7, 9.2) | 8.2 (6.8, 10.0) |
| onset to case_report | community-alive | 3.8 (2.3, 7.6) | 3.8 (2.4, 7.1) |
| onset to case_report | community-dead | 3.9 (3.1, 5.0) | 3.9 (3.2, 4.9) |
| onset to case_report | hospitalised-alive | 4.2 (3.7, 4.7) | 4.2 (3.8, 4.7) |
| onset to case_report | hospitalised-dead | 4.3 (3.9, 4.8) | 4.4 (3.9, 4.9) |
| onset to hospitalisation | hospitalised-alive | 4.8 (4.2, 5.5) | 4.8 (4.2, 5.5) |
| onset to hospitalisation | hospitalised-dead | 4.5 (4.0, 5.2) | 4.5 (4.1, 5.0) |
| onset to outcome_report | community-dead | 12.0 (8.5, 18.5) | 16.6 (9.1, 31.5) |

Posterior median (95% interval) of each delay’s mean in days. {.table}

The 95% intervals overlap for 9 of the 9 delay and pathway combinations.
`chronodist` truncates every delay at 60 days, so a recorded delay
longer than that can only be explained as an error. `chronofix` has no
upper limit and can instead lengthen the delay distribution. This
matters most for onset to outcome report in community deaths, where some
recorded delays are several months long.

``` r

res$draws |>
  subset(fit == "full" & delay == "error probability") |>
  dplyr::group_by(model) |>
  median_qi(mean) |>
  knitr::kable(
    digits = 4,
    caption = paste(
      "Posterior median and 95% interval of the probability that a",
      "recorded date is wrong."
    )
  )
```

| model      |   mean | .lower | .upper | .width | .point | .interval |
|:-----------|-------:|-------:|-------:|-------:|:-------|:----------|
| chronodist | 0.0155 | 0.0100 | 0.0235 |   0.95 | median | qi        |
| chronofix  | 0.0139 | 0.0075 | 0.0209 |   0.95 | median | qi        |

Posterior median and 95% interval of the probability that a recorded
date is wrong. {.table}

The two packages give similar probabilities that a recorded date is
wrong.

## Flagged errors

For every recorded date both packages give the posterior probability
that it is wrong.
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
gives it for `chronodist`, and the sampled error indicators give it for
`chronofix`.

``` r

f <- res$flags
ggplot(f, aes(x = p_error_cf, y = p_error_cd)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.4) +
  facet_wrap(~event, nrow = 1) +
  coord_equal() +
  labs(x = "P(error), chronofix", y = "P(error), chronodist") +
  theme_minimal()
```

![](ebola_files/figure-html/flags-plot-1.png)

Points on the dashed line are dates both packages give the same error
probability.

``` r

status <- function(p) {
  return(cut(
    p, c(-Inf, 0.05, 0.5, 0.95, Inf),
    labels = c("Correct", "Possible", "Likely", "Highly likely"),
    right = FALSE
  ))
}
tab <- table(
  chronodist = status(f$p_error_cd), chronofix = status(f$p_error_cf)
)
knitr::kable(
  as.data.frame.matrix(tab),
  caption = paste(
    "Recorded dates by error status (rows chronodist, columns chronofix),",
    "using the chronofix thresholds of 0.05, 0.5 and 0.95."
  )
)
```

|               | Correct | Possible | Likely | Highly likely |
|:--------------|--------:|---------:|-------:|--------------:|
| Correct       |    1607 |        0 |      0 |             0 |
| Possible      |       3 |        9 |      1 |             0 |
| Likely        |       0 |        2 |      2 |             0 |
| Highly likely |       0 |        4 |      4 |            11 |

Recorded dates by error status (rows chronodist, columns chronofix),
using the chronofix thresholds of 0.05, 0.5 and 0.95. {.table}

Of 1643 recorded dates, `chronodist` flags 23 and `chronofix` flags 18
as likely errors (posterior probability of at least 0.5). They agree on
17 of these. The correlation between the two error probabilities is
0.96. The dates where they disagree are outcome_report in
hospitalised-alive; outcome_report in hospitalised-dead; outcome_report
in community-dead; case_report in community-dead.

## Run time

Both packages ran 4 chains one after another, each on one core, and kept
500 draws per chain. `chronodist` used Stan’s default 1000 warmup
iterations. `chronofix` used the chronofix-analysis settings, a third of
the steps as burn-in and thinning by 8, run for 6000 steps so that it
kept the same number of draws. All `chronodist` fits in this article
used the development code at commit c3e8392. Other jobs were running on
the machine at the time, so the timings are a rough guide.

``` r

tm <- res$timing
knitr::kable(
  data.frame(
    Package = tm$model,
    `Compile (min)` = tm$compile / 60,
    `Sampling (min)` = tm$sample / 60,
    check.names = FALSE
  ),
  digits = 1,
  caption = "Wall time for four chains run one after another."
)
```

| Package    | Compile (min) | Sampling (min) |
|:-----------|--------------:|---------------:|
| chronodist |           0.1 |           29.4 |
| chronofix  |           0.0 |           35.7 |

Wall time for four chains run one after another. {.table}

The table separates the one-off Stan compilation from sampling.

*Effective sample size* (ESS) is the number of independent draws that
would give the same precision as the correlated draws a sampler returns.
Dividing it by the sampling time gives a measure of speed that accounts
for both the cost of each draw and how correlated the draws are. The
table below gives the bulk and tail ESS per second of each delay’s mean
by pathway and of the error probability, computed with
[`posterior::ess_bulk()`](https://mc-stan.org/posterior/reference/ess_bulk.html)
and
[`posterior::ess_tail()`](https://mc-stan.org/posterior/reference/ess_tail.html).

``` r

es <- subset(res$ess, model %in% c("chronodist", "chronofix"))
ess_summary <- do.call(rbind, lapply(split(es, es$model), function(d) {
  return(data.frame(
    Package = d$model[1],
    `Bulk ESS/s (min)` = min(d$bulk_per_s),
    `Bulk ESS/s (median)` = stats::median(d$bulk_per_s),
    `Tail ESS/s (min)` = min(d$tail_per_s),
    `Tail ESS/s (median)` = stats::median(d$tail_per_s),
    check.names = FALSE
  ))
}))
knitr::kable(
  ess_summary,
  digits = 2, row.names = FALSE,
  caption = paste(
    "Effective sample size per second of sampling, over the ten",
    "quantities."
  )
)
```

| Package | Bulk ESS/s (min) | Bulk ESS/s (median) | Tail ESS/s (min) | Tail ESS/s (median) |
|:---|---:|---:|---:|---:|
| chronodist | 1.10 | 2.17 | 0.58 | 0.81 |
| chronofix | 0.27 | 0.91 | 0.57 | 0.90 |

Effective sample size per second of sampling, over the ten quantities.
{.table}

``` r

ggplot(es, aes(x = bulk_per_s, y = paste(delay, pathway, sep = ", "))) +
  geom_point(aes(colour = model)) +
  scale_x_log10() +
  scale_y_discrete(limits = rev) +
  labs(x = "Bulk ESS per second (log scale)", y = NULL, colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](ebola_files/figure-html/ess-plot-1.png)

The figure shows the bulk ESS per second of each quantity.

The median bulk ESS per second of `chronodist` is 2.4 times that of
`chronofix`, and the median tail ESS per second is 0.9 times. The two
packages spend their time differently. `chronofix` updates the true
dates and error indicators of every case at each step, and its thinned
draws of the delay parameters are close to independent here.
`chronodist` samples only the model parameters, and the Hamiltonian
Monte Carlo sampler needed 7 gradient evaluations per draw on average,
with a largest tree depth of 3. Its cost is in each gradient, which sums
over a daily grid of about 250 days per date pattern and convolves each
inner node with a delay of up to 60 days. Refitting with a maximum delay
of 30 days took 12 ms per gradient and gave a median bulk ESS per second
of 6.6 on one chain, but forces the 33 of 1054 recorded delays that are
30 days or longer to be explained as errors.

## A real-time fit

During an outbreak some events have not happened yet when the line list
is extracted. A fit that treats these unrecorded dates as missing at
random sees only the delays that have already ended, so it estimates
them too short. This is *right truncation*: the observed delays are cut
off at the time the data were extracted. The `epidist` [getting started
vignette](https://epidist.epinowcast.org/articles/epidist.html) explains
it for a single delay. With `type = "real_time"` `chronodist` treats an
unrecorded date as either missing or not yet happened, for every delay
at once.

Here the line list is cut at 15 September 2014, near the peak of onsets
in these data. Cases with no date by then are dropped and later dates
are removed. A random sample of 501 of the remaining cases is fitted in
real time and retrospectively. The reference is a retrospective fit to
the final data of the same cases, with the dates recorded after the cut
put back. Each case’s pathway is taken from the final data, so its
outcome is assumed known. In practice the outcome of a recent case is
not known yet.

``` r

rt <- subset(
  res$draws,
  fit %in% c("final data", "real time", "retrospective") &
    delay != "error probability"
)
rt$fit <- factor(
  rt$fit,
  levels = c("final data", "real time", "retrospective"),
  labels = c(
    "Final data (reference)", "Cut, real time", "Cut, retrospective"
  )
)
ggplot(rt, aes(x = mean, y = pathway, colour = fit)) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~delay, ncol = 1, scales = "free") +
  scale_y_discrete(limits = rev) +
  labs(x = "Mean delay (days)", y = NULL, colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](ebola_files/figure-html/realtime-plot-1.png)

The retrospective fit to the cut line list gives shorter delays than the
reference for most delays, most clearly onset to hospitalisation and,
for deaths, hospitalisation to outcome report. The real-time fit is
close to the reference for these delays. The exception is onset to
outcome report in community deaths, where few outcomes had been reported
by the cut and the real-time estimate is long and uncertain. One
missingness probability is shared by every event here, although some
dates, such as hospitalisation, are missing more often than others.

## A covariate on a delay

Any delay parameter takes a `brms` formula, so a delay can vary with a
covariate in the same model. `data-raw/ebola-covariate.R` refits the
comparison cases with the period of each case’s first recorded date on
the log mean of the onset to hospitalisation delay,
`muhosp ~ 0 + outcome + period`.

``` r

ggplot(res$covariate, aes(x = ratio, y = period)) +
  stat_halfeye() +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  labs(
    x = paste(
      "Mean onset to hospitalisation delay relative to",
      "July to September 2014"
    ),
    y = NULL
  ) +
  theme_minimal()
```

![](ebola_files/figure-html/covariate-plot-1.png)

The figure shows the posterior ratio of the mean delay in each period to
that in July to September 2014.

## Reproducing the fits

From the root of the package source, with CmdStan, chronofix
(`remotes::install_github("epic-ic/chronofix")`) and `tidybayes`
installed:

``` bash
Rscript data-raw/ebola-data.R
Rscript data-raw/ebola-benchmark.R
Rscript data-raw/ebola-realtime.R
Rscript data-raw/ebola-covariate.R
Rscript data-raw/ebola-summarise.R
```

Each script lists the environment variables that set its sample size and
settings.

## Acknowledgements

The data are from Garske et al. (2017), the WHO Ebola Response Team and
the ministries of health of Guinea, Liberia and Sierra Leone who
collected them. The data selection, model structure and `chronofix`
settings are those of
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis) (MIT
licence) and [chronofix](https://github.com/epic-ic/chronofix) by Ed
Knock and Rebecca Nash.

## References

- Garske T, et al. (2017). Heterogeneities in the case fatality ratio in
  the West African Ebola outbreak 2013-2016. *Philosophical Transactions
  of the Royal Society B* 372: 20160308.
  [doi:10.1098/rstb.2016.0308](https://doi.org/10.1098/rstb.2016.0308).
- Ward T, Christie R, Paton RS, Cumming F, Overton CE (2022).
  Transmission dynamics of monkeypox in the United Kingdom: contact
  tracing study. *BMJ* 379: e073153.
  [doi:10.1136/bmj-2022-073153](https://doi.org/10.1136/bmj-2022-073153).
