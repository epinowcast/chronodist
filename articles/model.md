# The chronodist model

This page sets out the model `chronodist` fits. It is for readers who
want to know what the likelihood assumes and how it compares with
`chronofix`. To fit a model first, read the [getting started
article](https://samabbott.co.uk/chronodist/articles/chronodist.html).

The model follows `chronofix` ([Knock and Nash 2026](#ref-chronofix)).
`chronofix` treats the true dates and error indicators as latent
variables and samples them with the parameters. This extends the latent
variable approach of Ward et al. ([2022](#ref-ward2022transmission)) to
wrong and missing dates. `epidist` provides the same approach for a
single delay as its [latent
model](https://epidist.epinowcast.org/articles/model.html#the-latent-model).

`chronodist` sums the true dates and error indicators out of the
likelihood rather than sampling them. The error indicators are discrete,
so a model fitted with Hamiltonian Monte Carlo has to sum them out in
any case. The true dates could instead be sampled as continuous latent
times, as the `epidist` latent model does. Summing them out as well is a
choice made for speed. It leaves only the model parameters to sample,
and it lets people with the same pattern of dates share one likelihood
term. The model is fitted through `epidist` ([Howes et al.
2026](#ref-epidist)) and `brms` ([Bürkner 2017](#ref-brms)).

## 1 Overview

![The model for one person. A: events are linked by delays on a tree
with one root. B: each event has a true date, which is never observed
directly. A recorded date can be correct or wrong, an event can be
missing, and an event can be unrecorded because it has not happened by
the observation time.](figures/model-schematic.svg)

Figure 1.1: The model for one person. A: events are linked by delays on
a tree with one root. B: each event has a true date, which is never
observed directly. A recorded date can be correct or wrong, an event can
be missing, and an event can be unrecorded because it has not happened
by the observation time.

Figure [1.1](#fig:schematic) shows the pieces of the model.

- The events that can happen to a person, such as onset, report,
  hospital admission and death, are linked by delays. The delays form a
  tree. One *root* event starts it, and every other event follows
  exactly one earlier event, its *parent*.
- Each event has a true date. A child’s true date is its parent’s true
  date plus a delay drawn from that delay’s distribution.
- The line list holds the recorded dates. A recorded date is either
  correct or wrong. A wrong date can fall on any day in a fixed range.
- An event with no recorded date is either missing or has not happened
  yet.

The model asks which delay distributions and error and missingness
probabilities best explain what was recorded for everyone in the line
list. It adds up the probability of the recorded dates over every
possible set of true dates.

## 2 Notation

Each individual \\i\\ follows a *pathway* \\g_i\\, the set of events
\\\mathcal{E}\_g\\ that can happen to them. For example, a “hospital”
pathway might hold onset, report, hospital admission and death. A
“community” pathway might hold only onset and report.

Within a pathway the events form a tree.

- There is one root event \\r\\, usually onset.
- Every other event \\e\\ has one parent \\\pi(e)\\ and is reached from
  it by a delay \\k(e)\\.
- \\\mathcal{C}(e)\\ is the set of children of \\e\\.

Each event has a true date \\t_e\\, counted in whole days. The line list
holds a recorded date \\y_e\\ for some events and nothing for the rest.
The *observation time* \\T\\ is the day the line list was extracted. By
default it is the latest recorded date. `obs_time` sets it for every
row, or row by row as a column.

A delay may apply to several pathways. It then has one set of parameters
in all of them. Differences between pathways go in the `brms` formula of
the delay’s parameters.

For example, `muhospdeath ~ pathway` lets the mean log hospital
admission to death delay differ between pathways.

## 3 The delays

Each delay \\k\\ has a continuous distribution with density \\f_k\\. Its
family can be any that both `epidist` and `primarycensored` ([Abbott,
Brand, et al. 2026](#ref-primarycensored)) support. These are the
lognormal, gamma, Weibull, exponential and generalised gamma. Each of
its parameters takes a `brms` formula.

Dates are recorded to the day, so the model uses a daily version of each
delay. Let \\p_k(d)\\ be the probability that the child event falls
\\d\\ days after the day of its parent: \\ p_k(d) = \Pr\left(\lfloor
t^\*\_e \rfloor - \lfloor t^\*\_{\pi(e)} \rfloor = d\right), \quad d =
0, \dots, D - 1, \tag{3.1} \\ where \\t^\*\\ are the continuous event
times.

This is the double censored probability mass function of
`primarycensored`, with a primary and a secondary window of one day
each. The parent’s time within its day is uniform by default. With
`primary = "expgrowth"` it follows exponential growth at rate \\\rho\\
(`pgrowth`). The pmf is truncated at the maximum delay \\D\\
(`max_delay`) and normalised over \\0, \dots, D - 1\\.

### 3.1 Several delays

A pathway with several delays chains them along the tree. In Figure
[1.1](#fig:schematic)A the onset to death time is the onset to hospital
admission delay followed by the hospital admission to death delay. Each
delay has its own distribution and parameters.

The model never needs the distribution of the total time. It sums over
the true date of every event in between. A missing or wrong hospital
admission date is therefore handled by trying every day it could have
been.

Branches are independent given their parent’s date. The report date and
the hospital admission date both depend on the onset date, but not on
each other.

When an event in the middle of a chain has no recorded date, its true
day is summed over but its time within that day is not. Each delay is
applied from the start of the day. Two delays that are each half a day
long can then add up to zero or one day, but not to a fraction of a day.
This slightly blurs the total delay through that event. The effect is
small when delays are several days long, and grows as delays approach a
day.

## 4 The observation model

### 4.1 Errors

A recorded date is correct with probability \\1 - \epsilon\\ (`perror`).
Otherwise it is uniform over the \\N\\ days from `date_min` to the
observation time \\T\\, so \\N\\ is set row by row. By default
`date_min` is the earliest recorded date less the tree’s depth times
`max_delay`, the furthest a root can fall before a recorded date. This
widens the range of wrong dates beyond the recorded dates. Given a true
date \\t\\ and that the event is recorded, the probability of the
recorded date \\y\\ is \\ \Pr(y \mid t) = (1 - \epsilon)\\ \mathbb{1}(y
= t) + \frac{\epsilon}{N}. \tag{4.1} \\ The second term applies whatever
the true date is. So when the true date lies in the range, an erroneous
date can fall on it.

### 4.2 Missing dates and right truncation

An unrecorded event is either missing or has not happened yet. An event
that has happened by \\T\\ is unrecorded with probability \\\mu\\
(`pmiss`). An event after \\T\\ cannot be recorded. Recorded dates,
correct or not, are on or before \\T\\.

By default one \\\mu\\ applies to every event. With
`pmiss_by_event = TRUE` each event \\e\\ has its own \\\mu_e\\, and each
takes its own formula.

Each event \\e\\ has an *evidence* function \\\ell_e(t)\\, the
probability of what was recorded for it given its true date \\t\\. For a
recorded event, \\ \ell_e(t) = \mathbb{1}(t \le T)\\ (1 - \mu)
\left\[(1 - \epsilon)\\ \mathbb{1}(y_e = t) +
\frac{\epsilon}{N}\right\]. \tag{4.2} \\ For an unrecorded event, \\
\ell_e(t) = \mu\\ \mathbb{1}(t \le T) + \mathbb{1}(t \> T). \tag{4.3} \\
The second term corrects for right truncation. It applies to every delay
in the tree, not only the first.

A pathway with one event cannot inform \\\mu\\, as its one date is
always recorded. There the prior on \\\mu\\ alone sets it.

Use `obs_time = Inf` to fit without truncation. Every event is then
assumed to have happened, so an unrecorded event is missing. Then
\\\ell_e(t) = (1 - \mu) \left\[(1 - \epsilon)\\ \mathbb{1}(y_e = t) +
\epsilon / N\right\]\\ for a recorded event and \\\ell_e(t) = \mu\\
otherwise. The root window and \\N\\ then end at the latest recorded
date, or at the latest finite observation time of other rows.

### 4.3 The root event

The root event’s date has a prior \\q(t_r)\\. The `primary` argument of
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
sets it.

- `"curve"`, the default, is a smooth curve over calendar time,
  estimated with the delays.
- `"uniform"` is flat, the prior of `chronofix`.
- `"expgrowth"` follows exponential growth at rate \\\rho\\ (`pgrowth`).
- A data frame of `date` and `incidence` gives a fixed curve, for
  example one estimated by `epinowcast` ([Abbott et al.
  2024](#ref-epinowcast)) or `EpiNow2` ([Abbott, Hellewell, et al.
  2026](#ref-epinow2)).

The prior is zero outside the *root window*, the \\W\\ days from
`date_min` to \\T\\. With exponential growth, \\ q(t_r) =
\frac{\exp\\\rho (t_r - T)\\}{\sum\_{j = 0}^{W - 1} \exp(-\rho j)}. \\

Neither a flat nor a growth prior can follow an outbreak that rises and
then falls. The default curve can. It is shared by everyone, \\ q(t) =
\frac{\exp\\\eta(t)\\}{\sum\_{s} \exp\\\eta(s)\\}, \\ where the sum runs
over the root window. The log curve \\\eta\\ is the distributional
parameter `lroot`, a smooth in `root_day`, the day counted from
`date_min`. Its default formula is `lroot ~ s(root_day, k = min(5, W))`,
and the standard deviation of the smooth has a \\\text{Normal}(0, 1)\\
prior. A window of one or two days is too short for a curve, so the
prior is then flat.

This default is a middle ground. It lets the growth rate change over the
window, but not quickly. When an outbreak changes faster than that,
raise `k`, loosen the prior on the standard deviation, or both. Pass
them to
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
as its `formula` and `prior`.

Code

``` r

formula <- brms::bf(mu ~ 1, lroot ~ s(root_day, k = 10))
prior <- brms::prior(normal(0, 2), class = "sds", dpar = "lroot")
```

The `lroot` formula takes any `brms` smooth of `root_day` alone. More
basis functions follow sharper changes, but fit more slowly and give a
noisier curve.

![Mean error in imputed missing onsets by the day of each person's
earliest recorded date. Simulated outbreak that rises then falls,
analysed part way through with 40% of onsets missing, over 8 replicates.
The root curve here was a random walk on the growth rate rather than the
default smooth.](figures/chronodist-root-curve-bias.png)

Figure 4.1: Mean error in imputed missing onsets by the day of each
person’s earliest recorded date. Simulated outbreak that rises then
falls, analysed part way through with 40% of onsets missing, over 8
replicates. The root curve here was a random walk on the growth rate
rather than the default smooth.

Figure [4.1](#fig:root-curve-bias) shows why the root prior matters. A
flat or growth prior pulls imputed onsets early while cases rise and
late once they fall. A curve removes most of that bias.

The curve needs no case counts. Root events of the people who would be
in the line list form a point process with intensity proportional to
\\\exp\\\eta(t)\\\\. Given how many people are in the line list, each
person’s root date follows \\q(t)\\ restricted to those who are in it by
\\T\\. This is the likelihood in Section [5](#likelihood), with the
normalisation in Equation [(4.4)](#eq:entry) taken over the curve. Only
the shape of \\\eta\\ enters, so its level is fixed. Section
[10](#limitations) sets out what the curve can and cannot do.

### 4.4 Entry to the line list

By default an individual is in the line list once their root event has
happened. Many line lists are defined by a later event instead. For
example, a hospital line list holds people once they have been admitted.
Such a line list is truncated on its entry event as well.

The `entry` argument of
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
names that event. Each individual’s likelihood is then divided by the
probability that their entry event happened by \\T\\: \\
\Pr(t\_{\text{entry}} \le T) = \sum\_{u = 0}^{W - 1} q(T - u)\\
F\_{\text{path}}(u), \tag{4.4} \\ where \\F\_{\text{path}}\\ is the cdf
of the sum of the delays on the path from the root to the entry event.
The root prior spans `date_min` to \\T\\.

## 5 The likelihood

The likelihood of individual \\i\\ sums over all true dates: \\ L_i =
\sum\_{\\t_e\\} q(t_r)\\ \ell_r(t_r) \prod\_{e \ne r}
p\_{k(e)}\\\left(t_e - t\_{\pi(e)}\right) \ell_e(t_e). \tag{5.1} \\ The
error indicators are already summed out in Equations [(4.2)](#eq:ev-obs)
and [(4.3)](#eq:ev-miss). With an entry event, \\L_i\\ is divided by
Equation [(4.4)](#eq:entry). An individual with no recorded date is not
in the line list, so \\L_i\\ is divided instead by the probability that
the entry event happened by \\T\\ and at least one date is recorded.
That is Equation [(4.4)](#eq:entry) less the same sum over the root with
every date unrecorded, where an unrecorded event contributes \\\mu\\ if
it happened by \\T\\ and \\1\\ otherwise. It is the same for every
individual in a pathway with the same parameters and root window. With
`obs_time = Inf` it is one less the probability that every event is
missing.

### 5.1 How this relates to epidist and primarycensored

`epidist` fits one delay at a time with two models that correct for
censoring and truncation.

- The [latent
  model](https://epidist.epinowcast.org/articles/model.html#the-latent-model)
  samples the exact primary and secondary event times as continuous
  parameters ([Ward et al. 2022](#ref-ward2022transmission); [Park et
  al. 2024](#ref-park2024estimating)).
- The [marginal
  model](https://epidist.epinowcast.org/articles/model.html#the-marginal-model)
  integrates the exact times out using the censored delay distributions
  of `primarycensored`, and aggregates identical observations.

`chronodist` takes the marginal route. Within each day it uses the
`primarycensored` pmf in Equation [(3.1)](#eq:pmf), as the marginal
model does. It also sums over which day each event fell on, because a
recorded date may be wrong or missing. For one delay with both dates
recorded and no errors, each person’s term is the `primarycensored` pmf
of their delay, as in the marginal model.

Right truncation is handled differently. The `epidist` models divide
each delay by the probability that it ended by \\T\\, given its primary
event. `chronodist` instead keeps people whose later events have not
happened, as unrecorded events (Equation [(4.3)](#eq:ev-miss)). The term
\\\mathbb{1}(t \> T)\\ in that equation lets those events fall after
\\T\\, which corrects the delays leading to them. With an entry event,
the likelihood is divided by the probability of entry by \\T\\ (Equation
[(4.4)](#eq:entry)).

`chronofix` is the latent model’s counterpart. It samples the true
times, and it also samples the error indicators.

If you use `chronodist`, please also cite `primarycensored` and
`epidist`, as `epidist` asks for its marginal model.

## 6 Computation

Equation [(5.1)](#eq:lik) is a sum over every combination of true dates.
`chronodist` computes it exactly. Nothing in this section changes the
model.

### 6.1 Message passing

The sum over true dates factorises along the tree. A *message*
\\m_e(s)\\ is the probability of everything recorded at or below event
\\e\\, given that its parent falls on day \\s\\. Messages are passed
from each event to its parent, starting at the leaves: \\ m\_{e}(s) =
\sum\_{d = 0}^{D - 1} p\_{k(e)}(d)\\ \ell_e(s + d) \prod\_{c \in
\mathcal{C}(e)} m\_{c}(s + d). \tag{6.1} \\ The likelihood is then a sum
over the root’s date: \\ L_i = \sum\_{s} q(s)\\ \ell_r(s) \prod\_{c \in
\mathcal{C}(r)} m\_{c}(s). \tag{6.2} \\ This is the sum-product
algorithm on a tree.

### 6.2 The grid

The root can fall on any day of the root window. Near the recorded dates
the sums run over a daily grid. The grid runs from \\\min_e y_e - hD\\
to \\\max_e y_e + hD\\, where \\h\\ is the depth of the pathway’s tree.
It stops at \\T\\.

A root before the grid or after the latest recorded date makes every
recorded date wrong. Before the grid every event has happened, so the
root’s message is a constant. After the latest recorded date it depends
only on the days to \\T\\, and is computed as for the probability of no
recorded date.

An event with nothing recorded at or below it can fall after the end of
the grid. It and everything below it are then unrecorded with
probability one. That mass is added to the message in closed form, as
one minus the delay’s cdf.

### 6.3 Leaves in closed form

For a leaf, the message in Equation [(6.1)](#eq:msg) has a closed form.
Let \\F_k\\ be the cdf of \\p_k\\. For a recorded leaf, \\ m_e(s) = (1 -
\mu) \left\[(1 - \epsilon)\\ p\_{k}(y_e - s) + \frac{\epsilon}{N}
F\_{k}(T - s)\right\]. \\ For an unrecorded leaf, \\ m_e(s) = \mu
F\_{k}(T - s) + 1 - F\_{k}(T - s). \\ With `obs_time = Inf`, \\F_k(T -
s)\\ is replaced by one. These messages are constant except within \\D\\
days of \\y_e\\ or of \\T\\, so only those days are computed.

A row whose dates all fall long before \\T\\ takes a cheaper path with
the same value. Its roots up to \\h(D - 1)\\ days before \\T\\ see no
truncation, so their messages are those for `obs_time = Inf` times the
\\\mu\\ terms. For later roots every recorded date is wrong, so their
sum depends only on the pathway and which events are recorded. It is
computed once per draw for each such pattern.

### 6.4 Inner events

Inner events use the full convolution in Equation [(6.1)](#eq:msg). Each
day is one dot product of the delay pmf with the child’s belief. The
belief is first scaled by its maximum to avoid underflow.

This follows the dot-product convolution `convolve_with_rev_pmf()` in
[`EpiNow2`](https://github.com/epiforecasts/EpiNow2/blob/v1.9.0/inst/stan/functions/convolve.stan)
([Abbott, Hellewell, et al. 2026](#ref-epinow2)). `EpiNow2` convolves
forward in time with a reversed pmf. Here the message runs back from a
child’s date to its parent’s, so the forward pmf is used and no reversal
is needed.

### 6.5 Sharing work across individuals

Dates are stored relative to each individual’s earliest recorded date.
This changes nothing in the likelihood and keeps each row’s grid short.

1.  Rows are aggregated. Individuals with the same pathway, dates,
    covariates and observation time share a row with a weight \\n\\. The
    likelihood of a row is \\n \log L_i\\.
2.  Delay pmfs are built once per stratum. A *stratum* is a set of rows
    with the same covariates, and so the same distributional parameters.
    Each delay’s pmf in Equation [(3.1)](#eq:pmf) is computed once per
    stratum rather than once per row. The entry probability in Equation
    [(4.4)](#eq:entry) is computed once per stratum and pathway.

An R version of the likelihood convolves every event, leaves included.
It is an independent check of the closed forms used in Stan. The tests
compare the two. They also compare the R version with a brute-force sum
over every combination of true dates.

## 7 Priors

Each delay takes its default priors from `epidist` for its family. The
intercept of the error probability has a \\\text{Normal}(-3, 1.5)\\
prior on the logit scale. The intercept of the missingness probability
has a \\\text{Normal}(-2, 1.5)\\ prior on the logit scale. The growth
rate has a \\\text{Normal}(0, 0.1)\\ prior. The standard deviation of
the root curve’s smooth has a \\\text{Normal}(0, 1)\\ prior. The curve’s
intercept is fixed at zero, as only its shape enters the likelihood. Any
of these can be changed through the `prior` argument of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

## 8 Reconstructing the true dates

The fit gives posterior draws of the parameters but not of the true
dates.
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
recovers them for each draw by forward filtering, backward sampling.

1.  Run the upward pass of Equation [(6.1)](#eq:msg) and keep each
    event’s belief \\b_e(t) = \ell_e(t) \prod\_{c} m_c(t)\\.
2.  Draw the root date from \\q(s)\\ b_r(s)\\.
3.  Moving down the tree, draw each event’s date given its parent’s:
    \\\Pr(t_e = t\_{\pi(e)} + d) \propto p\_{k(e)}(d)\\
    b_e(t\_{\pi(e)} + d)\\.
4.  A recorded date is an error if it differs from the drawn true date.
    If they match it is still an error with probability \\(\epsilon / N)
    / \\(1 - \epsilon) + \epsilon / N\\\\.

[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md)
returns these draws.
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md)
returns each draw as an imputed line list.
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
summarises them as the probability each recorded date is wrong, the
posterior median and 95% interval of every true date and the probability
that an unrecorded event has happened. Dates are flagged as possible,
likely and highly likely errors at error probabilities of 0.05, 0.5 and
0.95, as in `chronofix`.

## 9 Comparison with chronofix

### 9.1 How chronofix works

`chronofix` ([Knock and Nash 2026](#ref-chronofix)) fits the model in
Figure [1.1](#fig:schematic) by data augmentation. Each recorded date
gets a latent true time and a latent indicator of whether it is wrong.
Each missing date gets a latent true time. A Metropolis-Hastings sampler
updates these latent values and the delay parameters in turn.

Given the latent true times, each delay’s likelihood is just the density
of the gap between parent and child. This makes the model easy to write
down and to extend. Each group of people, such as those who died and
those who recovered, has its own set of events and its own copy of each
delay.

### 9.2 Strengths and limitations of chronofix

`chronofix` has these strengths.

- It models the true dates, wrong dates and missing dates of a person
  jointly, so each date is checked against all the others.
- True times are continuous, so there is no daily approximation within a
  chain of delays.
- It gives each recorded date a probability of being wrong, and a
  corrected line list, in a form field teams can use.

It also makes assumptions that can bias its estimates.

- No right truncation. Every event in a group is assumed to have
  happened. During an outbreak, people with long delays have often not
  reached their later events yet. Treating those events as missing at
  random leaves the long delays out, so every delay looks too short. The
  bias is largest for the delays furthest down the tree, such as
  hospital admission to death.
- A flat prior on the first event. There is no term for the date of the
  root event, so a missing onset is equally likely on any day of the
  date range. During growth, recent onsets are more common than early
  ones. A flat prior then pushes imputed onsets too early, which makes
  delays from onset too long. In decline the bias runs the other way.
- The error range. A wrong date is uniform over the date range, other
  than the true day. By default that range runs from 30 days before the
  earliest recorded date to 30 days after the latest. The width of the
  range sets how likely any one wrong date is. A wider range makes each
  wrong date less likely, so the model leans towards explaining an
  outlying date with a longer delay rather than an error. The range also
  lets true and wrong dates fall after the line list was extracted,
  which cannot happen.
- One error and one delay model per group. There are no covariates.
  Differences by place, time or age need separate groups, and groups
  share no information.
- Cost. Every latent date and indicator has to be updated at each step,
  so the cost grows with the size of the line list.

### 9.3 What chronodist changes

`chronodist` keeps the tree of delays, the uniform error model and the
outputs of `chronofix`. The outputs are the probability that each
recorded date is wrong, a posterior for every true date, error flags at
the same thresholds and imputed line lists. The table sets out what
differs.

|  | `chronofix` | `chronodist` |
|----|----|----|
| Inference | Metropolis-Hastings with data augmentation. True dates and error indicators are sampled alongside the parameters. | True dates and error indicators are summed out. Parameters are sampled with Hamiltonian Monte Carlo in Stan through `brms`. True dates are recovered afterwards. |
| Time | True times are continuous. Delays use continuous densities. | True dates are whole days. Delays use double censored daily pmfs from `primarycensored`, truncated at a maximum delay. |
| Wrong dates | Uniform over the days in the date range other than the true day. By default the range runs from 30 days before the earliest recorded date to 30 days after the latest. True dates must also fall in the range. | Uniform over every day from `date_min` to the observation time. By default this runs from a tree’s depth of `max_delay` before the earliest recorded date to the latest. A wrong date can fall on the true day when that day is in the range. True dates are not bounded by the range. |
| Right truncation | Every event in the group is assumed to have happened. | An unrecorded event is either missing or has not happened yet. This corrects right truncation in every delay. `obs_time = Inf` assumes every event has happened. |
| Missingness | Not modelled. Missing dates are imputed. | The probability a date is missing is a parameter, shared or per event. It is needed to tell missing events from those that have not happened. |
| Entry | Not modelled. | A line list can be defined by an event after the root, such as hospital admission. |
| Groups | Each group has its own copy of each delay. | A delay is shared across the pathways it applies to. Pathway differences go in its formula. [`as_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/as_chronodist_delays.md) converts a `chronofix` delay map. |
| Covariates | None. | Every delay parameter and the error, missingness and growth parameters take a `brms` formula, including random effects. |
| Root event | Flat over the date range. | A curve over calendar time by default. Flat or exponential growth as options. The growth rate also sets the time within the day of each parent event. |
| Families | Gamma and lognormal. | Also Weibull, exponential and generalised gamma. |
| Priors | Beta on the error probability. Gamma and inverse gamma for gamma delays. Normal and gamma (on the precision) for lognormal delays. | `epidist` defaults for each family. Normal priors on the logit scale for the error and missingness probabilities (Section [7](#priors)). |

## 10 Assumptions and limitations

- Each individual’s pathway is known. A pathway must not encode an
  outcome that has not happened by the observation time.
- The line list is defined by its root event, or by one entry event
  given as `entry`. The entry probability uses the root prior, so it is
  only as good as that prior and the choice of `date_min`.
- Missingness does not depend on how long ago the event happened. In
  practice a date can be missing at one extraction and recorded at a
  later one, such as an onset filled in after follow-up. The model reads
  such a date as missing at random, not as a date still to be recorded.
- Wrong dates are uniform over a fixed range, with one error probability
  for every event of an individual. Real errors often fall near the true
  date, such as typos and swapped day and month, and differ between
  events.
- Individuals with no recorded date are dropped, and the likelihood is
  conditioned on at least one recorded date. The probability of that
  uses the root prior over `date_min` to \\T\\, as entry conditioning
  does.

### 10.1 The root curve

A flat or exponential growth prior on the root date cannot follow an
outbreak that rises and then falls. Missing root dates are then imputed
with bias, as in Figure [4.1](#fig:root-curve-bias). The default curve
follows a rise and fall, but it has limits of its own.

- It is a smooth of the log daily number of line-listed root events. It
  has no renewal process, no reproduction number and no link to
  infections.
- The default, `k = min(5, W)` with a \\\text{Normal}(0, 1)\\ prior on
  the standard deviation, lets the growth rate change, but not quickly.
  It smooths sharp peaks and fast changes in growth, so imputed root
  dates near a sharp peak are pulled towards its flanks. Raise `k` or
  loosen the prior when the outbreak changes faster (Section
  [4.3](#root)).
- The basis functions spread over the whole root window. The same `k`
  therefore gives a smoother curve over a longer window.
- Near \\T\\ the curve is a nowcast from the line list alone. Recent
  root events are mostly not yet in the line list, so the last week or
  two of the curve is uncertain and leans on the smooth’s trend. The
  start of the window, before the earliest recorded date, is also
  informed by little data.
- A fixed curve is treated as known, with no uncertainty.
- Fits are slower than with a flat prior.

The curve’s job is to impute root dates and correct the delays. For
incidence itself, renewal models such as
[`EpiNow2`](https://epiforecasts.io/EpiNow2/) and nowcasting models such
as [`epinowcast`](https://package.epinowcast.org) use case counts and a
model of transmission, and are the better tool.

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

Bürkner, Paul-Christian. 2017. “brms: An R Package for Bayesian
Multilevel Models Using Stan.” *Journal of Statistical Software* 80 (1):
1–28. <https://doi.org/10.18637/jss.v080.i01>.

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
