# The chronodist model

This page sets out the model `chronodist` fits, for readers who want to
know what the likelihood assumes and how it compares with `chronofix`.
To fit a model first, read the [getting started
article](https://samabbott.co.uk/chronodist/articles/chronodist.html).

The model follows `chronofix` ([Knock and Nash 2026](#ref-chronofix)).
`chronofix` treats the true dates and error indicators as latent
variables and samples them with the parameters. This extends the latent
variable approach of Ward et al. ([2022](#ref-ward2022transmission)),
which `epidist` provides as its [latent
model](https://epidist.epinowcast.org/articles/model.html), to wrong and
missing dates. The main change here is that the true dates and error
indicators are summed out of the likelihood rather than sampled. This
lets the model be fitted with Hamiltonian Monte Carlo through `epidist`
([Howes et al. 2026](#ref-epidist)) and `brms` ([Bürkner
2017](#ref-brms)). Section [9](#chronofix) lists where the two models
are the same and where they differ.

## 1 Overview

![The model for one person. A: events are linked by delays on a tree
with one root. B: each event has a true date, which is never observed
directly. A recorded date can be correct or wrong, an event can be
missing, and in real time an event can be unrecorded because it has not
happened by the observation time.](figures/model-schematic.svg)

Figure 1.1: The model for one person. A: events are linked by delays on
a tree with one root. B: each event has a true date, which is never
observed directly. A recorded date can be correct or wrong, an event can
be missing, and in real time an event can be unrecorded because it has
not happened by the observation time.

Figure [1.1](#fig:schematic) shows the pieces of the model.

- **Events and delays.** The events that can happen to a person, such as
  onset, report, hospital admission and death, are linked by delays. The
  delays form a tree. One *root* event starts it, and every other event
  follows exactly one earlier event, its *parent*.
- **True dates.** Each event has a true date. The true dates are linked
  by the delays: a child’s true date is its parent’s true date plus a
  delay drawn from that delay’s distribution.
- **Recorded dates.** The line list holds what was written down. A
  recorded date is either correct or wrong. A wrong date can fall on any
  day in the line list’s date range.
- **Unrecorded events.** An event with no recorded date is either
  missing or, in real time, has not happened yet.

The model asks which true dates, delay distributions and error and
missingness probabilities best explain what was recorded for everyone in
the line list. It adds up the probability of the recorded dates over
every possible set of true dates, so the true dates never have to be
sampled.

The model is defined in three places in the package. The Stan likelihood
is in `inst/stan/chronodist_functions.stan`. An R version used for
testing and post-processing is in `R/likelihood.R`. The data preparation
is in `R/data.R`.

## 2 Notation

Each individual \\i\\ follows a *pathway* \\g_i\\, the set of events
\\\mathcal{E}\_g\\ that can happen to them. For example, a “hospital”
pathway might hold onset, report, hospitalisation and death, and a
“community” pathway only onset and report. Within a pathway the events
form a tree. There is one root event \\r\\, usually onset. Every other
event \\e\\ has one parent \\\pi(e)\\ and is reached from it by a delay
\\k(e)\\. We write \\\mathcal{C}(e)\\ for the children of \\e\\.

A delay may apply to several pathways. It then has one set of parameters
in all of them. Differences between pathways go in the `brms` formula of
the delay’s parameters, for example `muhospdeath ~ pathway`.

Each event has a true date \\t_e\\, counted in whole days. The line list
holds a recorded date \\y_e\\ for some events and nothing for the rest.
The *observation time* \\T\\ is the day the line list was extracted.

Dates are stored relative to each individual’s earliest recorded date.
This changes nothing in the likelihood but means individuals with the
same pattern of dates share a row (Section [6](#computation)).

## 3 The delays

Each delay \\k\\ has a continuous distribution with density \\f_k\\ from
a family supported by both `epidist` and `primarycensored` ([Abbott,
Brand, et al. 2026](#ref-primarycensored)). These are the lognormal,
gamma, Weibull, exponential and generalised gamma. Each of its
parameters takes a `brms` formula.

Dates are recorded to the day, so the model uses a daily version of each
delay. Let \\p_k(d)\\ be the probability that the child event falls
\\d\\ days after the day of its parent: \\ p_k(d) = \Pr\left(\lfloor
t^\*\_e \rfloor - \lfloor t^\*\_{\pi(e)} \rfloor = d\right), \quad d =
0, \dots, D - 1, \tag{3.1} \\ where \\t^\*\\ are the continuous event
times. This is the double censored probability mass function of
`primarycensored`, with a primary and secondary window of one day. The
parent time within its day is uniform or, with `primary = "expgrowth"`,
follows exponential growth at rate \\\rho\\ (`pgrowth`). The pmf is
truncated at the maximum delay \\D\\ (`max_delay`) and normalised over
\\0, \dots, D - 1\\.

### 3.1 Several delays

A pathway with several delays chains them along the tree. In Figure
[1.1](#fig:schematic) the onset to death time is the onset to hospital
admission delay followed by the hospital admission to death delay. Each
delay has its own distribution and parameters. The model never needs the
distribution of the total time directly. It sums over the true date of
every event in between, so a missing or wrong hospital admission date is
handled by trying every day it could have been. Branches are independent
given their parent’s date. For example, the report date and the hospital
admission date both depend on the onset date but not on each other.

When an event in the middle of a chain has no recorded date, its true
day is summed over, but its time within that day is not tracked. Each
delay is applied from the start of the day. For example, two delays that
are each half a day long can only add up to zero or one day, never to a
fraction of a day. This slightly blurs the total delay through that
event. The effect is small when delays are several days long, and grows
as delays approach a day.

## 4 The observation model

### 4.1 Errors

A recorded date is correct with probability \\1 - \epsilon\\ (`perror`).
Otherwise it is uniform over the \\N\\ days from `date_min` to the
observation time \\T\\. An erroneous date can therefore fall on the true
date. Given a true date \\t\\ and that the event is recorded, the
probability of the recorded date \\y\\ is \\ \Pr(y \mid t) = (1 -
\epsilon)\\ \mathbb{1}(y = t) + \frac{\epsilon}{N}. \tag{4.1} \\

### 4.2 Missing dates and real-time truncation

With `real_time = TRUE` (the default) an unrecorded event is either
missing or has not happened yet. An event that has happened by \\T\\ is
unrecorded with probability \\\mu\\ (`pmiss`). An event after \\T\\
cannot be recorded. Recorded dates, correct or not, are on or before
\\T\\.

Each event \\e\\ has an *evidence* function \\\ell_e(t)\\, the
probability of what was recorded for it given its true date \\t\\. For a
recorded event, \\ \ell_e(t) = \mathbb{1}(t \le T)\\ (1 - \mu)
\left\[(1 - \epsilon)\\ \mathbb{1}(y_e = t) +
\frac{\epsilon}{N}\right\]. \tag{4.2} \\ For an unrecorded event, \\
\ell_e(t) = \mu\\ \mathbb{1}(t \le T) + \mathbb{1}(t \> T). \tag{4.3} \\
The second term is what corrects for right truncation. It applies to
every delay in the tree, not only the first.

With `real_time = FALSE` every event is assumed to have happened.
Unrecorded dates are missing at random and \\\mu\\ is dropped. Then
\\\ell_e(t) = (1 - \epsilon)\\ \mathbb{1}(y_e = t) + \epsilon / N\\ for
a recorded event and \\\ell_e(t) = 1\\ otherwise.

### 4.3 The root event

The root event’s date has a prior \\q(t_r)\\. By default it is flat.
With `primary = "expgrowth"` it follows exponential growth, \\ q(t_r) =
\frac{\exp\\\rho (t_r - T)\\}{\sum\_{j = 0}^{W - 1} \exp(-\rho j)}, \\
over the \\W\\ days from `date_min` to \\T\\. In real time the root
event must have happened by \\T\\, so \\q(t_r) = 0\\ for \\t_r \> T\\.
The line list is assumed to hold the individuals whose root event has
happened.

## 5 The likelihood

The likelihood of individual \\i\\ sums over all true dates: \\ L_i =
\sum\_{\\t_e\\} q(t_r)\\ \ell_r(t_r) \prod\_{e \ne r}
p\_{k(e)}\\\left(t_e - t\_{\pi(e)}\right) \ell_e(t_e). \tag{5.1} \\ The
error indicators are summed out in Equations [(4.2)](#eq:ev-obs) and
[(4.3)](#eq:ev-miss).

The sum over true dates factorises along the tree. A *message*
\\m_e(s)\\ is the probability of everything recorded at or below event
\\e\\, given that its parent falls on day \\s\\. Messages are passed
from each event to its parent, starting at the leaves: \\ m\_{e}(s) =
\sum\_{d = 0}^{D - 1} p\_{k(e)}(d)\\ \ell_e(s + d) \prod\_{c \in
\mathcal{C}(e)} m\_{c}(s + d). \tag{5.2} \\ Here \\s\\ is the parent’s
date. The likelihood is then a sum over the root’s date: \\ L_i =
\sum\_{s} q(s)\\ \ell_r(s) \prod\_{c \in \mathcal{C}(r)} m\_{c}(s).
\tag{5.3} \\

### 5.1 The grid

The sums run over a finite daily grid. Every true date that matters lies
within \\hD\\ days of a recorded date, where \\h\\ is the depth of the
pathway’s tree. The grid runs from \\\min_e y_e - hD\\ to \\\max_e y_e +
hD\\. In real time it stops at \\T\\.

An event with nothing recorded at or below it can fall after the end of
the grid. It and everything below it are then unrecorded with
probability one. That mass is added to the message in closed form, as
one minus the delay’s cdf.

### 5.2 Leaves in closed form

For a leaf the message in Equation [(5.2)](#eq:msg) has a closed form.
Let \\F_k\\ be the cdf of \\p_k\\. For a recorded leaf in real time, \\
m_e(s) = (1 - \mu) \left\[(1 - \epsilon)\\ p\_{k}(y_e - s) +
\frac{\epsilon}{N} F\_{k}(T - s)\right\]. \\ For an unrecorded leaf in
real time, \\ m_e(s) = \mu F\_{k}(T - s) + 1 - F\_{k}(T - s). \\ Outside
real time \\F_k(T - s)\\ is replaced by one. These messages are constant
except within \\D\\ days of \\y_e\\ or of \\T\\. Only those days are
computed.

Inner events use the full convolution in Equation [(5.2)](#eq:msg). Each
day is one dot product of the delay pmf with the child’s belief, after
scaling the belief by its maximum to avoid underflow. This follows the
dot-product convolution `convolve_with_rev_pmf()` in
[`EpiNow2`](https://github.com/epiforecasts/EpiNow2/blob/v1.9.0/inst/stan/functions/convolve.stan)
([Abbott, Hellewell, et al. 2026](#ref-epinow2)). `EpiNow2` convolves
forward in time with a reversed pmf. Here the message runs back from a
child’s date to its parent’s, so the forward pmf is used and no reversal
is needed.

## 6 Computation

Two steps keep the cost down.

1.  Rows are aggregated. Individuals with the same pathway, relative
    dates, covariates and truncation share a row with a weight \\n\\.
    The likelihood of a row is \\n \log L_i\\. The observation time is
    capped at \\\max_e y_e + (h + 1) D\\, as beyond that it has no
    effect. This lets more rows be aggregated.
2.  Delay pmfs are built once per stratum. A *stratum* is a set of rows
    with the same covariates, and so the same distributional parameters.
    Each delay’s pmf in Equation [(3.1)](#eq:pmf) is computed once per
    stratum rather than once per row.

The R version in
[`.cd_upward()`](https://samabbott.co.uk/chronodist/reference/dot-cd_upward.md)
convolves every node, leaves included. It is an independent check of the
closed forms used in Stan. The tests compare the two. They also compare
the R version with a brute-force sum over every combination of true
dates.

## 7 Priors

Each delay takes its default priors from `epidist` for its family. The
error probability has a \\\text{Normal}(-3, 1.5)\\ prior on the logit
scale for its intercept. The missingness probability has a
\\\text{Normal}(-2, 1.5)\\ prior on the logit scale. The growth rate has
a \\\text{Normal}(0, 0.1)\\ prior. Any of these can be changed through
the `prior` argument of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

## 8 Reconstructing the true dates

The fit gives posterior draws of the parameters but not of the true
dates.
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
recovers them for each draw by forward filtering, backward sampling.

1.  Run the upward pass of Equation [(5.2)](#eq:msg) and keep each
    event’s belief \\b_e(t) = \ell_e(t) \prod\_{c} m_c(t)\\.
2.  Draw the root date from \\q(s)\\ b_r(s)\\.
3.  Moving down the tree, draw each event’s date given its parent’s:
    \\\Pr(t_e = t\_{\pi(e)} + d) \propto p\_{k(e)}(d)\\
    b_e(t\_{\pi(e)} + d)\\.
4.  A recorded date is an error if it differs from the drawn true date.
    If they match it is still an error with probability \\(\epsilon / N)
    / \\(1 - \epsilon) + \epsilon / N\\\\.

Averaging over draws gives the probability each recorded date is wrong,
a posterior for every true date, and in real time the probability that
an unrecorded event has happened.
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md)
turns this into a corrected line list. Dates are flagged as possible,
likely and highly likely errors at error probabilities of 0.05, 0.5 and
0.95, as in `chronofix`.

## 9 Comparison with chronofix

### 9.1 How chronofix works

`chronofix` ([Knock and Nash 2026](#ref-chronofix)) fits the same
picture as Figure [1.1](#fig:schematic) by data augmentation. Each
recorded date gets a latent true time and a latent indicator of whether
the recorded date is wrong. Each missing date gets a latent true time. A
Metropolis-Hastings sampler (`monty`) updates these latent values and
the delay parameters in turn. Given the latent true times, each delay’s
likelihood is a simple density of the gaps between parent and child. The
cost of each step grows with the number of recorded and missing dates,
and the sampler has to move every latent value as well as the
parameters. Every event in a person’s group is assumed to have happened,
and unrecorded dates are treated as missing at random.

### 9.2 What chronodist changes, and why

- **Latent dates are summed out.** The sum over true dates and error
  indicators is done exactly on a daily grid. This leaves only the model
  parameters to sample, so Hamiltonian Monte Carlo can be used through
  `brms`. The true dates are recovered after fitting (Section
  [8](#postprocess)).
- **Real-time truncation.** During an outbreak an unrecorded event may
  not have happened yet. Treating it as missing at random makes every
  delay look too short. `chronodist` adds a missingness probability so
  it can tell the two apart.
- **Formulas in place of groups.** `chronofix` gives each group its own
  copy of every delay. Here a delay is shared, and differences between
  pathways, or any other covariate, go in a `brms` formula. This allows
  partial pooling and covariates on the error and missingness
  probabilities too.
- **More delay families and censoring.** Delays can use any family that
  `epidist` and `primarycensored` support, discretised with double
  censoring.
- **A prior on the root date.** An unrecorded root date is informed by a
  flat or exponential growth prior rather than only the date range.

### 9.3 Same as chronofix

- Events are linked by a tree of delays within each group or pathway,
  with one parent per event.
- A recorded date is correct with one probability shared across events,
  and otherwise uniform over a range of dates.
- With `real_time = FALSE`, unrecorded dates are missing at random and
  every event in the pathway is assumed to have happened.
- Gamma and lognormal delays are available.
- The outputs are the same: the posterior probability that each recorded
  date is wrong, a posterior for every true date, error flags at the
  same thresholds and a corrected line list.

### 9.4 Different from chronofix

|  | `chronofix` | `chronodist` |
|----|----|----|
| Inference | Metropolis-Hastings with data augmentation, extending the latent variable approach of Ward et al. ([2022](#ref-ward2022transmission)). True dates and error indicators are sampled alongside the parameters (`monty`). | True dates and error indicators are summed out. Parameters are sampled with Hamiltonian Monte Carlo in Stan through `brms`. True dates are recovered afterwards (Section [8](#postprocess)). |
| Time | True times are continuous: the recorded day plus a uniform time within it. Delays use continuous densities. | True dates are whole days. Delays use double censored daily pmfs from `primarycensored`, truncated at `max_delay`. |
| Erroneous dates | Uniform over the range excluding the true date. The range is the earliest and latest recorded dates widened by `date_buffer` (30 days by default). | Uniform over `date_min` to the observation time, which includes the true date. No date can be recorded after the line list was extracted. |
| Real time | Every event in the group is assumed to have happened. | With `real_time = TRUE` an unrecorded event is missing (`pmiss`) or has not happened yet. This corrects right truncation in every delay. |
| Missingness | Not modelled. Missing dates are imputed. | In real time the probability a date is missing is a parameter. It is needed to tell missing events from those that have not happened. |
| Groups | Each group has its own copy of each delay. | A delay is shared across the pathways it applies to. Pathway differences go in its formula. [`as_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/as_chronodist_delays.md) converts a `chronofix` delay map. |
| Covariates | None. | Every delay parameter, `perror`, `pmiss` and `pgrowth` takes a `brms` formula, including random effects. |
| Root event | No prior on its date beyond the date range. | Flat or exponential growth (`pgrowth`). The growth rate also sets the time within the day of each parent event. |
| Families | Gamma and lognormal. | Also Weibull, exponential and generalised gamma. |
| Priors | Beta on the error probability. Gamma and inverse gamma for gamma delays. Normal and gamma (on the precision) for lognormal delays. | `epidist` defaults for each family. Normal priors on the logit scale for `perror` and `pmiss` (Section [7](#priors)). |

## 10 Assumptions and limitations

- Each individual’s pathway is known. In real time a pathway must not
  encode an outcome that has not happened yet.
- Individuals enter the line list once their root event has happened. A
  line list defined by a later event, such as hospital admission, is not
  corrected for truncation on that event.
- One missingness probability applies to every event of an individual,
  though it can vary between individuals through its formula.
- The likelihood does not condition on an individual having at least one
  recorded date, although individuals with none are dropped.

## References

Abbott, Sam, Sam Brand, James Mba Azam, Carl Pearson, Sebastian Funk,
and Kelly Charniga. 2026. *Primarycensored: Primary Event Censored
Distributions*. <https://doi.org/10.5281/zenodo.13632839>.

Abbott, Sam, Joel Hellewell, Katharine Sherratt, et al. 2026. *EpiNow2:
Estimate Real-Time Case Counts and Time-Varying Epidemiological
Parameters*. <https://doi.org/10.5281/zenodo.3957489>.

Bürkner, Paul-Christian. 2017. “brms: An R Package for Bayesian
Multilevel Models Using Stan.” *Journal of Statistical Software* 80 (1):
1–28. <https://doi.org/10.18637/jss.v080.i01>.

Howes, Adam, Sang Woo Park, and Sam Abbott. 2026. *Epidist: Estimate
Epidemiological Delay Distributions with ’Brms’*.
<https://doi.org/10.5281/zenodo.14213017>.

Knock, Ed, and Rebecca Nash. 2026. *Chronofix: Probabilistic Line List
Date Correction and Delay Estimation*.
<https://github.com/epic-ic/chronofix>.

Ward, Thomas, Rachel Christie, Robert S Paton, Fergus Cumming, and
Christopher E Overton. 2022. “Transmission Dynamics of Monkeypox in the
United Kingdom: Contact Tracing Study.” *BMJ* 379.
<https://doi.org/10.1136/bmj-2022-073153>.
