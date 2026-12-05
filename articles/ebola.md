# Ebola: comparing chronodist with chronofix

This article fits `chronodist` and
[chronofix](https://epic-ic.github.io/chronofix/) to the West African
Ebola line list analysed in
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis). It
compares delay estimates, the dates each package flags as wrong and
speed. For how the two models differ, see the [comparison in the model
vignette](https://samabbott.co.uk/chronodist/articles/model.html#chronofix).
For a real-time fit of the same line list, see the [real-time
article](https://samabbott.co.uk/chronodist/articles/real-time.md).

The fits are run by the scripts in `data-raw/` of the package source,
and this article loads small files of their results.

``` r

library(ggplot2)
library(tidybayes)
res <- readRDS("ebola-results.rds")
scaling <- readRDS("ebola-scaling.rds")
meta <- res$meta
# Readable labels for event, delay and pathway names.
label <- function(x) {
  x <- gsub("-", ", ", gsub("_", " ", x, fixed = TRUE), fixed = TRUE)
  return(paste0(toupper(substring(x, 1, 1)), substring(x, 2)))
}
```

## Data and model

The line list is the supplementary data of Garske et al. (2017),
compiled by the WHO Ebola Response Team. `data-raw/ebola-data.R`
downloads it and filters it as chronofix-analysis does, which leaves
7439 confirmed cases. Each case has up to four dates: symptom onset,
case report, hospitalisation and outcome report. Cases follow one of
four pathways: community or hospitalised, alive or dead. Both packages
are fitted to the same random sample of 500 cases, drawn within pathway.

chronofix-analysis gives each pathway its own copy of every delay.
`chronodist` defines each delay once, lists the pathways it applies to
and puts pathway differences in the formula.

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
formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1
)
```

Both fits are retrospective: unrecorded dates are treated as missing at
random.

## Delay estimates

``` r

full <- subset(res$draws, fit == "full" & delay != "error probability")
full$delay <- label(full$delay)
full$pathway <- label(full$pathway)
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
delay’s mean. The 95% intervals overlap for 9 of the 9 delays by
pathway. The estimates differ most for onset to outcome report in
community deaths, where some recorded delays are several months long.
`chronodist` truncates delays at 60 days, so it explains these as
errors, while `chronofix` lengthens the delay. The median probability
that a recorded date is wrong is 0.016 in `chronodist` and 0.014 in
`chronofix`.

## Flagged errors

Both packages give the posterior probability that each recorded date is
wrong.

``` r

f <- res$flags
f$event <- label(f$event)
ggplot(f, aes(x = p_error_cf, y = p_error_cd)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.4) +
  facet_wrap(~event, nrow = 1) +
  coord_equal() +
  labs(x = "P(error), chronofix", y = "P(error), chronodist") +
  theme_minimal()
```

![](ebola_files/figure-html/flags-plot-1.png)

Of 1643 recorded dates, `chronodist` flags 23 and `chronofix` flags 18
as likely wrong (probability at least 0.5), and they agree on 17.

## Speed

We measure speed as the smallest bulk effective sample size (ESS) over
every delay’s mean and standard deviation and the error probability,
divided by the sampling time. Each package ran one chain on one core,
one fit after another, so that the comparison is on a single core. In
normal use `chronodist` runs its chains in parallel. `chronodist` ran
500 warmup and 500 sampling iterations. `chronofix` ran 2000 steps
without thinning and kept the second half. Other jobs were running on
the machine, so the timings are a rough guide.

``` r

ggplot(scaling, aes(x = n, y = ess_per_s, colour = package)) +
  geom_line() +
  geom_point() +
  scale_x_log10(breaks = unique(scaling$n)) +
  scale_y_log10() +
  labs(
    x = "Cases in the line list", y = "Minimum bulk ESS per second",
    colour = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](ebola_files/figure-html/scaling-plot-1.png)

The `chronofix` runs for 2000 and 5000 cases were shorter (1500 and 1000
steps), so their ESS per second is less certain. Across these sizes
`chronodist` gave 15 to 584 times the ESS per second of `chronofix`.
`chronofix` updates every case’s dates at each step, so its cost grows
with the number of cases. `chronodist` evaluates each unique date
pattern once per gradient, and the number of patterns grows more slowly.

## Reproducing the fits

From the root of the package source, with CmdStan, chronofix
(`remotes::install_github("epic-ic/chronofix")`) and `tidybayes`
installed:

``` bash
Rscript data-raw/ebola-data.R
Rscript data-raw/ebola-benchmark.R
Rscript data-raw/ebola-summarise.R
```

`data-raw/ebola-scaling.R` runs the speed comparison. Each script lists
the environment variables that set its sample size and settings.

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
