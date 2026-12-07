# Articles

### Getting started

- [Getting started with
  chronodist](https://chronodist.epinowcast.org/articles/chronodist.md):

  Simulate a line list, fit the model and correct the dates

### Background

How the model works and how it relates to other packages.

- [The chronodist
  model](https://chronodist.epinowcast.org/articles/model.md):

  The delay tree, the observation model and the likelihood behind
  chronodist

- [chronodist and
  chronofix](https://chronodist.epinowcast.org/articles/chronofix.md):

  What chronodist keeps from chronofix, where it differs, and what each
  choice costs

- [chronodist and the epinowcast
  ecosystem](https://chronodist.epinowcast.org/articles/ecosystem.md):

  How chronodist relates to the epidist models and what it uses from
  primarycensored, epidist, brms, epinowcast and EpiNow2

### Case studies

Worked fits to line lists, with real data or a simulated outbreak.

- [Ebola: comparing chronodist with
  chronofix](https://chronodist.epinowcast.org/articles/ebola.md):

  Delay estimates, flagged date errors and speed on the West African
  Ebola line list

- [Ebola: delays over time and by
  country](https://chronodist.epinowcast.org/articles/ebola-covariates.md):

  A delay that changes with calendar time and differs between countries,
  fitted with brms formulas on the West African Ebola line list

- [Real-time delays: adjusting for right censoring and
  truncation](https://chronodist.epinowcast.org/articles/real-time.md):

  How fits to the line list available on a date recover the delays of a
  retrospective fit to the same people, with and without the right
  censoring and truncation adjustment, in a simulated outbreak and the
  West African Ebola line list

### Simulation studies

Simulated line lists that show when a modelling choice matters.

- [Epidemic phase and the root-date
  prior](https://chronodist.epinowcast.org/articles/growth-rates.md):

  How the prior on the date of the first event biases imputed dates and
  delays when incidence grows or declines

- [chronodist and epidist: when to model delays
  jointly](https://chronodist.epinowcast.org/articles/joint-delays.md):

  chronodist recovers epidist simulations with one delay and epidist
  recovers chronodist simulations, until dates are missing or wrong
  across several delays

- [Missing and wrong
  dates](https://chronodist.epinowcast.org/articles/missing-and-wrong-dates.md):

  How to model missing dates and wrong dates, and when a simpler model
  biases the delays
