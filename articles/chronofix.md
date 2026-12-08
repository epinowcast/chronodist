# epidisttree and chronofix

## 1 Introduction

This page is for users who know `chronofix` and want to see how
`epidisttree` differs from it. For a first `epidisttree` fit, see the
[getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)
instead.

### 1.1 What are we going to do

`chronofix` ([Knock and Nash 2026](#ref-chronofix)), by Ed Knock and
Rebecca Nash, treats the true dates and error indicators of a line list
as latent variables and samples them with the delay parameters. It
extends the latent variable models of Ward et al.
([2022](#ref-ward2022transmission)) and Park et al.
([2024](#ref-park2024estimating)) from a single delay to a set of delays
linked through shared events. It also allows for wrong and missing
dates. The idea of modelling line list dates this way, as true dates on
a tree of delays with wrong and missing records, comes from `chronofix`.
We set out what the two packages share and where they differ. For each
difference we say what it costs, if anything, and where `chronofix` does
better.

### 1.2 What you will learn

- What the two packages share.
- Six places where they differ, and what each costs.
- How to set up a `chronofix`-like model in `epidisttree`.

### 1.3 What might I need to know

The page assumes you have read [the epidisttree
model](https://epidisttree.epinowcast.org/articles/model.html). For
`chronofix` itself, see its
[documentation](https://epic-ic.github.io/chronofix/). The [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html) fits
both packages to the same line list.

## 2 Two models side by side

![One person's onset and hospital admission in each model. A: chronofix
samples a continuous true time and an error indicator for each date. B:
epidisttree sums over every whole day each event could fall on, and
draws dates after the fit.](figures/chronofix-epidisttree.svg)

Figure 2.1: One person’s onset and hospital admission in each model. A:
chronofix samples a continuous true time and an error indicator for each
date. B: epidisttree sums over every whole day each event could fall on,
and draws dates after the fit.

Figure [2.1](#fig:side-by-side) shows one person in each model. Table
[2.1](#tab:compare) compares the two models feature by feature.

|  | `chronofix` | `epidisttree` |
|----|----|----|
| Inference | Metropolis-Hastings with data augmentation. True dates and error indicators are sampled alongside the parameters. | True dates and error indicators are summed out. Parameters are sampled with Hamiltonian Monte Carlo in Stan through `brms`. True dates are recovered afterwards. |
| Time | True times are continuous. Delays use continuous densities. | True dates are whole days. Delays use double censored daily pmfs from `primarycensored`, truncated at a maximum delay. |
| Wrong dates | Uniform over the days in the date range other than the true day. By default the range runs from 30 days before the earliest recorded date to 30 days after the latest. True dates must also fall in the range. | Set by an error family. The default is uniform over every day from `date_min` to the observation time. Kernels near the true date and mixtures are also available. By default the range runs from the longest sum of maximum delays along a path before the earliest recorded date to the latest. A wrong date can fall on the true day when that day is in the range. True dates are not bounded by the range. |
| Right censoring and truncation | Every event in the group is assumed to have happened, and the line list is assumed complete. | An unrecorded event is either missing or has not happened yet, which corrects right censoring in every delay. With `entry`, each person is divided by the probability that their entry event happened by the observation date, which corrects right truncation. `obs_date = Inf` assumes every event has happened. |
| Missingness | Not modelled. Missing dates are imputed. | The probability a date is missing is a parameter, shared by default, with a per-event offset set by formula. It is needed to tell missing events from those that have not happened, near the observation time, and is left out when no row is censored. |
| Entry | Not modelled. | A line list can be defined by an event after the root, such as hospital admission. |
| Groups | Each group has its own copy of each delay. | A delay is shared across the pathways it applies to. Pathway differences go in its formula. [`as_epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/as_epidisttree_delays.md) converts a `chronofix` delay map to a format `epidisttree` can use. |
| Covariates | None. | Every delay parameter and the error, missingness and growth parameters take a `brms` formula, including random effects. |
| Root event | Flat over the date range. | A curve over calendar time by default. Flat or exponential growth as options. The growth rate also sets the time within the day of each parent event. |
| Families | Gamma and lognormal. | Also Weibull, exponential and generalised gamma. |
| Priors | Beta on the error probability. Gamma and inverse gamma for gamma delays. Normal and gamma (on the precision) for lognormal delays. | `epidist` defaults for each family. Normal priors on the logit scale for the error and missingness probabilities. |

Table 2.1: The two models, feature by feature. {.table}

## 3 How chronofix works

As in the latent variable models of Ward et al.
([2022](#ref-ward2022transmission)) and Park et al.
([2024](#ref-park2024estimating)), `chronofix` fits the model by data
augmentation (Figure [2.1](#fig:side-by-side)A). Those models sample the
true primary and secondary times of one delay as parameters. `chronofix`
does the same for every event in a chain of delays, and adds an
indicator of whether each recorded date is wrong. So each recorded date
gets a latent true time and a latent error indicator, and each missing
date gets a latent true time. A Metropolis-Hastings sampler updates
these latent values and the delay parameters in turn.

Given the latent true times, each delay’s likelihood is the density of
the gap between parent and child. Each group of people, such as those
who died and those who recovered, has its own set of events and its own
copy of each delay.

`chronofix` has these strengths.

- It models the true dates, wrong dates and missing dates of a person
  jointly, so each date is checked against all the others.
- True times are continuous, so there is no daily approximation within a
  chain of delays.
- It gives each recorded date a probability of being wrong, and a
  corrected line list, in a form field teams can use.

## 4 What the two packages share

Both packages link true dates by a tree of delays, can place a wrong
date uniformly over a range, and give the same outputs. The outputs are
the probability that each recorded date is wrong, a posterior for every
true date, error flags at the same thresholds and imputed line lists. We
can use
[`as_epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/as_epidisttree_delays.md)
to convert a `chronofix` delay map to a format that `epidisttree` can
use.

## 5 Where epidisttree differs

`epidisttree` differs from `chronofix` in six ways. Table
[2.1](#tab:compare) lists them, and the sections below set out each one
and any cost it brings.

- It sums the latent dates out rather than sampling them (Section
  [5.1](#inference)).
- It works in whole days rather than continuous time (Section
  [5.2](#days)).
- It gives every row an observation time, which corrects right censoring
  (Section [5.3](#censoring)).
- It has a prior on the date of the root event, by default a curve
  estimated with the delays (Section [5.4](#root)).
- Wrong dates fall over a different range (Section [5.5](#errors)).
- Delays are shared across groups and take `brms` formulas (Section
  [5.6](#covariates)).

### 5.1 Summing out the latent dates

Two separate choices are involved (Table [2.1](#tab:compare), Inference
row). One is whether the latent dates are sampled or summed out. The
other is which sampler fits the model.

`chronofix` samples every latent date and indicator with a
Metropolis-Hastings sampler. `epidisttree` sums them out of the
likelihood (Figure [2.1](#fig:side-by-side)B) and samples only the
parameters, with Hamiltonian Monte Carlo in Stan through `brms`. Either
approach could be fitted with either sampler. A sampler like that of
`chronofix` could sum the dates out. Stan could sample the true dates as
continuous latent times, as the `epidist` [latent
model](https://epidist.epinowcast.org/articles/model.html#the-latent-model)
does. Only the error indicators must be summed out in Stan, because they
are discrete.

Summing out the true dates is a modelling choice, not something Stan or
`epidist` forces. For a single delay, `epidist` has both a latent and a
marginal model, and the latent model does better in very few settings
([Howes et al. 2026](#ref-epidist)). The marginal model is also faster
in most settings. People with the same pattern of dates then share one
likelihood term. True dates are drawn after the fit.

In `chronofix` every date and indicator has to be updated at each step,
so the cost grows with the size of the line list. In the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html)
`epidisttree` gives more effective samples per second at every size we
tried. But `chronofix` is easier to write down and to extend, as each
new piece is one more conditional update. A change to the `epidisttree`
likelihood also needs a change to the Stan code and its R reference.

### 5.2 Whole days

`chronofix` uses continuous true times (Table [2.1](#tab:compare), Time
row). A correct recorded date is the day its true time falls on, and the
sampler moves each time within its day. `epidisttree` uses whole days,
with the double censored daily pmfs of `primarycensored`.

Daily pmfs match how dates are recorded and allow the sum over true
dates. For a single delay they lose nothing. In a chain of delays they
are a small approximation. An event in the middle of a chain has one
time within its day, which ends the delay into it and starts the delay
out of it. Each pmf integrates over that time on its own, so the two
delays do not share it. This slightly widens the total delay through
that event, more so for delays of about a day (see the [model
article](https://epidisttree.epinowcast.org/articles/model.html#several-delays)).
`chronofix` tracks the time within the day, so it has no such
approximation.

Each pmf is also truncated at `max_delay`, while `chronofix` has no
maximum delay. A recorded delay longer than `max_delay` is then read as
a wrong date rather than a long delay. The [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html) shows
this for community deaths. Raising `max_delay` avoids it, at the cost of
a slower fit.

### 5.3 Right censoring

`chronofix` assumes every event in a group has happened (Table
[2.1](#tab:compare), Right censoring and truncation row). During an
outbreak, people with long delays have often not reached their later
events yet. Treating those events as missing at random leaves the long
delays out, so every delay looks too short. The bias is largest for the
delays furthest down the tree, such as hospital admission to death.

`epidisttree` gives every row an observation time, the latest recorded
date by default. An unrecorded event is either missing or has not
happened by then. This corrects right censoring in every delay.
`obs_date = Inf` assumes every event has happened, as `chronofix` does.

The cost falls on rows near the observation time. There an unrecorded
event may be missing or not yet happened, and `epidisttree` uses the
probability that a date is missing to tell the two apart. It assumes
this probability does not depend on how long ago the event happened.
Rows whose dates are all long before the observation time have no events
that could fall after it, so the missingness model does not affect their
delays. For a line list analysed after the outbreak, `obs_date = Inf`
gives the same assumption as `chronofix` and needs no missingness model
to separate the two. The [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html)
shows how well real-time fits recover the true delays of a simulated
outbreak.

### 5.4 The root prior

`chronofix` has no term for the date of the root event, so a missing
onset is equally likely on any day of the date range (Table
[2.1](#tab:compare), Root event row). During growth, recent onsets are
more common than early ones. A flat prior then pushes imputed onsets too
early. In decline the bias runs the other way. The [growth-rates
article](https://epidisttree.epinowcast.org/articles/growth-rates.html)
finds that the root prior moves the delays little, except where
incidence falls and delays are long. There a flat prior shortens the
delays from onset.

`epidisttree` puts a smooth curve over calendar time on the root date by
default, estimated with the delays. Flat and exponential growth priors
are options.

The curve removes most of the bias in imputed onsets when cases rise and
fall. It is slower to fit, it smooths sharp peaks, and it is uncertain
near the observation time. A flat prior is simpler, and matters less
when few root dates are missing. The [growth-rate
article](https://epidisttree.epinowcast.org/articles/growth-rates.html)
compares the priors on simulated outbreaks.

### 5.5 The error model

This section sets the `chronofix` error model beside the error families
of `epidisttree`.

In `epidisttree` an error family sets where a wrong date falls (Table
[2.1](#tab:compare), Wrong dates row). The default, `"uniform"`, spreads
it over every day from `date_min` to the observation time. The
`"laplace"` and `"normal"` families put it near the true date, and a
mixture such as `c("uniform", "laplace")` does both. The [model
article](https://epidisttree.epinowcast.org/articles/model.html#errors)
gives the details. Apart from the true day, the `epidisttree` error
model is strictly more general than the `chronofix` one.

The `chronofix` error model is the uniform family over another range.
There a wrong date is uniform over the date range, other than the true
day. By default that range runs from 30 days before the earliest
recorded date to 30 days after the latest. Setting `date_min` 30 days
before the earliest record matches its start. Two differences remain. A
`chronofix` wrong date cannot fall on the true day, and its range can
end after the line list was extracted, which cannot happen.

The width of the range sets how likely any one uniform wrong date is. A
wider range makes each such date less likely, so the model leans towards
explaining an outlying date with a longer delay rather than an error.
The `epidisttree` range ends at the observation time, so no date falls
after extraction. It starts far enough back that any root that could
lead to a recorded date is in it. The start can be set with `date_min`,
and the end row by row with `obs_date`. The default start moves back as
`max_delay` grows, so a longer maximum delay makes each uniform wrong
date a little less likely. A kernel does not depend on the range, so a
mixture with a kernel weakens its pull on dates close to their true
date.

### 5.6 Groups and covariates

In `chronofix` each group has its own copy of each delay, with no
covariates (Table [2.1](#tab:compare), Groups and Covariates rows).
Differences by place, time or age need separate groups, and groups share
no information.

In `epidisttree` a delay is shared across the pathways it applies to.
Every delay parameter and the error, missingness and growth parameters
take a `brms` formula, including random effects.

Shared delays and formulas let groups borrow strength and let delays
vary with covariates. The `chronofix` set-up, with a separate copy of
each delay per group, is one setting of these formulas (Section
[6](#chronofix-settings)). The [Ebola covariates
article](https://epidisttree.epinowcast.org/articles/ebola-covariates.html)
fits a delay that changes over time and by country.

## 6 epidisttree, chronofix settings

“epidisttree, chronofix settings” is `epidisttree` fitted with the
assumptions of `chronofix`.

- `obs_date = Inf`, so every event is assumed to have happened.
- `primary = "uniform"`, for a flat root prior.
- `0 + pathway` in the formula of each delay parameter, for one copy of
  each delay per pathway.
- A gamma or lognormal family, the two `chronofix` supports.

The [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html) fits
this setup alongside `chronofix` and the `epidisttree` defaults, all
with `obs_date = Inf` and pathway formulas.

## References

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
