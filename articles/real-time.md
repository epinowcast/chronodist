# Real-time delays: Ebola partway through the epidemic

During an outbreak some events have not happened yet when a line list is
extracted. A fit that treats these unrecorded dates as missing at random
sees only the delays that have already ended, so it estimates them too
short. This is right truncation. Given the date the line list was
extracted, `obs_time`, `chronodist` treats an unrecorded date as either
missing or not yet happened, for every delay at once. The `epidist`
[getting started
vignette](https://epidist.epinowcast.org/articles/epidist.html) explains
right truncation for a single delay.

This article uses the West African Ebola line list of the [Ebola
article](https://samabbott.co.uk/chronodist/articles/ebola.md), cut
partway through the epidemic. The fits are run by scripts in `data-raw/`
of the package source, and this article loads a small file of their
results.

``` r

library(ggplot2)
library(tidybayes)
res <- readRDS("real-time-results.rds")
meta <- res$meta
# Readable labels for delay and pathway names, and for each fit.
label <- function(x) {
  x <- gsub("-", ", ", gsub("_", " ", x, fixed = TRUE), fixed = TRUE)
  return(paste0(toupper(substring(x, 1, 1)), substring(x, 2)))
}
fit_label <- c(
  "final data" = "Final data (reference)", "real time" = "Cut, real time",
  retrospective = "Cut, retrospective"
)
fit_colour <- scale_colour_manual(
  values = stats::setNames(c("#F8766D", "#00BA38", "#619CFF"), fit_label),
  aesthetics = c("colour", "fill")
)
div <- meta$divergent
```

## The line list in real time

The line list is cut at 15 September 2014. Cases with no date by then
are dropped and later dates are removed. A random sample of 501 of the
remaining cases is fitted with and without `obs_time`.

``` r

data <- as_epidist_chronodist_model(
  ebola, delays,
  pathway = "pathway", obs_time = as.Date("2014-09-15"), max_delay = 60
)
```

The delays and formula are those of the [Ebola
article](https://samabbott.co.uk/chronodist/articles/ebola.html#data-and-model).
The reference is a retrospective fit to the same cases in the final
data, with the dates recorded after the cut put back.

``` r

rt <- subset(res$draws, delay != "error probability")
rt$fit <- factor(fit_label[rt$fit], levels = fit_label)
rt$delay <- label(rt$delay)
rt$pathway <- label(rt$pathway)
ggplot(rt, aes(x = mean, y = pathway, colour = fit)) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  fit_colour +
  facet_wrap(~delay, ncol = 1, scales = "free") +
  scale_y_discrete(limits = rev) +
  labs(x = "Mean delay (days)", y = NULL, colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](real-time_files/figure-html/realtime-plot-1.png)

The retrospective fit to the cut line list gives shorter delays than the
reference, most clearly for onset to hospitalisation and, for deaths,
hospitalisation to outcome report. The real-time fit is closer to the
reference for onset to hospitalisation and most other delays, though it
overshoots hospitalisation to outcome report for survivors. It does much
worse for onset to outcome report in community deaths, with a median
mean delay of 45 days against 15 in the reference. Few community deaths
had an outcome report by the cut, so the data say little about this
delay in real time. These three fits had 0 divergent transitions between
them.

## Delays that change over time and by country

Any delay parameter takes a `brms` formula, so a delay can vary over
time and by place, as in the `epidist` [Ebola
vignette](https://epidist.epinowcast.org/articles/ebola.html). Here the
log mean of onset to hospitalisation has a smooth over the week of each
case’s first recorded date and an effect for each country.

``` r

formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome + country + s(week, k = 5), shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1
)
```

``` r

wk <- res$week
wk$fit <- factor(fit_label[wk$fit], levels = fit_label)
ggplot(wk, aes(x = week, y = mean, fill = fit, colour = fit)) +
  stat_lineribbon(.width = c(0.5, 0.9), alpha = 0.3) +
  fit_colour +
  geom_vline(xintercept = meta$trunc, linetype = "dashed") +
  annotate(
    "text",
    x = meta$trunc, y = Inf, label = "Cut", hjust = 1.2, vjust = 1.5
  ) +
  labs(
    x = "Week of first recorded date",
    y = "Mean onset to hospitalisation (days)",
    fill = NULL, colour = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](real-time_files/figure-html/week-plot-1.png)

The figure shows the mean delay for a hospitalised survivor in Guinea,
with 50% and 90% intervals, up to the cut. No final-data reference is
shown, as that fit did not include these covariates. In the last week
before the cut the retrospective fit gives a median of 4.5 days. This is
what we expect when recent cases with long delays have not been admitted
yet. The real-time fit instead rises from 4.7 days in July to 6.3 days,
with wide intervals, so these data cannot say whether the delay grew.
The retrospective fit had 30 of 500 divergent transitions and the
real-time fit 0 of 500, so the retrospective curve may be less reliable
and the comparison is a rough guide.

``` r

ggplot(res$country, aes(x = ratio, y = country)) +
  stat_halfeye() +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  labs(x = "Mean onset to hospitalisation relative to Guinea", y = NULL) +
  theme_minimal()
```

![](real-time_files/figure-html/country-plot-1.png)

The figure shows the real-time posterior ratio of the mean delay in each
country to that in Guinea. The median ratio is 1.26 for Liberia and 0.94
for Sierra Leone.

**Limitations.** A missing onset can only be imputed back from later
dates. How likely each earlier date is depends on the shape of the
outbreak, which is a deconvolution problem. `chronodist` uses a flat or
exponential growth prior for the onset, which cannot follow an outbreak
that rises and then falls.

- [EpiNow2](https://epiforecasts.io/EpiNow2/) and
  [epinowcast](https://package.epinowcast.org/) estimate the incidence
  curve jointly with the delays, with a time-varying growth rate.
- `chronodist` could take a growth process like theirs, or an incidence
  curve they estimate, as its onset prior. This needs more work.

Each case’s pathway is also taken from the final data here, so its
outcome is assumed known. In practice the outcome of a recent case is
not known yet. See the [model
limitations](https://samabbott.co.uk/chronodist/articles/model.html#limitations).

## Reproducing the fits

From the root of the package source, with CmdStan and `tidybayes`
installed:

``` bash
Rscript data-raw/ebola-data.R
Rscript data-raw/ebola-realtime.R
Rscript data-raw/ebola-covariate.R
Rscript data-raw/ebola-summarise.R
```
