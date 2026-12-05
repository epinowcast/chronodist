# Changelog

## chronodist 0.0.0.9000

- This is the first version of `chronodist`. It extends the line list
  date correction model of `chronofix` as an `epidist` model type fitted
  with `brms`.
- The latent true dates and error indicators are summed out on a daily
  grid, so only the model parameters are sampled, with Hamiltonian Monte
  Carlo.
- Every delay, the error probability and the missingness probability
  take a `brms` formula.
- Unrecorded events can be either missing or not yet happened, which
  corrects real-time right truncation across every delay.
- Whether `obs_time` is given now sets the observation model, in place
  of `type`. With it unrecorded events may not have happened yet, and
  without it they are missing at random
  ([\#70](https://github.com/seabbs/chronodist/issues/70)).
- Delays can follow any family `epidist` and `primarycensored` support.
- For pathways of depth one or two in which every event below the root
  has at most one child, the likelihood is summed in closed form from
  tables built once per stratum rather than on a daily grid. On 500
  Ebola cases with a maximum delay of 60 days this cuts the time per
  gradient from 35 ms to 2.5 ms. It also makes the Stan likelihood agree
  with the R reference in retrospective fits and when the observation
  time is past the end of the grid. Other trees still use the grid
  ([\#64](https://github.com/seabbs/chronodist/pull/64)).
- The likelihood builds each stratum’s delays only for the pathways its
  rows follow, and its per-row code no longer allocates and size-checks
  whole arrays. On the same cases this cuts the time per gradient from
  2.5 ms to 1.3 ms. One chain each of 1000 warm-up and 1000 sampling
  iterations gives about 100 times the bulk ESS per second of
  `chronofix`. `data-raw/ebola-benchmark.R` now writes that comparison,
  and `options(chronodist.profile = TRUE)` adds Stan
  [`profile()`](https://rdrr.io/r/stats/profile.html) blocks to the
  likelihood ([\#74](https://github.com/seabbs/chronodist/pull/74)).
- Delay pmfs are built from the `primarycensored` log CDFs with guards
  in the upper tail, so a model with long delays no longer fails at
  initialisation with a NaN log density when using `primarycensored`
  1.6.0 ([\#52](https://github.com/seabbs/chronodist/issues/52)).
- In real time each individual’s likelihood is conditioned on at least
  one recorded date, as individuals with none are dropped. This removes
  a downward bias in `pmiss`, largest on short pathways. It combines
  with entry conditioning, and `posterior_predict()` replicates only
  individuals with a recorded date. Real-time fits now use the root
  window from `date_min` to `obs_time` without `entry` or
  `primary = "expgrowth"` too
  ([\#68](https://github.com/seabbs/chronodist/pull/68)).
- The model vignette separates the model from its computation, relates
  the likelihood to the `epidist` latent and marginal models, and sets
  out the strengths and limitations of `chronofix`. The README follows
  the epinowcast structure and no longer prints sampler output
  ([\#62](https://github.com/seabbs/chronodist/pull/62)).
- [`simulate_chronodist()`](https://samabbott.co.uk/chronodist/reference/simulate_chronodist.md)
  draws each delay with
  [`primarycensored::rpcens()`](https://primarycensored.epinowcast.org/reference/rprimarycensored.html),
  so simulated delays follow the double censored, truncated pmf the
  likelihood uses. A new `max_delay` argument (default 30, as in
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md))
  truncates them
  ([\#63](https://github.com/seabbs/chronodist/issues/63)).
- [`summarise_draws_by()`](https://samabbott.co.uk/chronodist/reference/summarise_draws_by.md)
  summarises all draws as one group when `by` is empty
  ([\#21](https://github.com/seabbs/chronodist/issues/21)).
- [`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
  [`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md)
  and the new
  [`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md)
  return draws in the long format of `tidybayes`, with delay summaries
  from
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html)
  ([\#72](https://github.com/seabbs/chronodist/pull/72)).
- New
  [`plot_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_delays.md),
  [`plot_chronodist_probs()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_probs.md)
  and
  [`plot_chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_dates.md)
  plot the delays, probabilities and corrected dates in the style of
  `epidist`, and the getting started vignette uses them
  ([\#72](https://github.com/seabbs/chronodist/pull/72)).
