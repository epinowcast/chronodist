# chronodist 0.0.0.9000

- This is the first version of `chronodist`.
  It extends the line list date correction model of `chronofix` as an `epidist` model type fitted with `brms`.
- The latent true dates and error indicators are summed out on a daily grid, so only the model parameters are sampled, with Hamiltonian Monte Carlo.
- Every delay, the error probability and the missingness probability take a `brms` formula.
- Unrecorded events can be either missing or not yet happened, which corrects real-time right truncation across every delay.
- `as_epidist_chronodist_model()` takes the model type as one argument, `type = "real_time"` (the default) or `type = "retrospective"`, in place of `real_time`.
  The getting started vignette explains the choice and the reference page lists each type's default priors.
- Delays can follow any family `epidist` and `primarycensored` support.
- For pathways of depth one or two in which every event below the root has at most one child, the likelihood is summed in closed form from tables built once per stratum rather than on a daily grid.
  On 500 Ebola cases with a maximum delay of 60 days this cuts the time per gradient from 35 ms to 2.5 ms.
  It also makes the Stan likelihood agree with the R reference in retrospective fits and when the observation time is past the end of the grid.
  Other trees still use the grid ([#64](https://github.com/seabbs/chronodist/pull/64)).
- Delay pmfs are built from the `primarycensored` log CDFs with guards in the upper tail, so a model with long delays no longer fails at initialisation with a NaN log density when using `primarycensored` 1.6.0 (#52).
- In real time each individual's likelihood is conditioned on at least one recorded date, as individuals with none are dropped.
  This removes a downward bias in `pmiss`, largest on short pathways.
  It combines with entry conditioning, and `posterior_predict()` replicates only individuals with a recorded date.
  Real-time fits now use the root window from `date_min` to `obs_time` without `entry` or `primary = "expgrowth"` too ([#68](https://github.com/seabbs/chronodist/pull/68)).
- The model vignette separates the model from its computation, relates the likelihood to the `epidist` latent and marginal models, and sets out the strengths and limitations of `chronofix`.
  The README follows the epinowcast structure and no longer prints sampler output ([#62](https://github.com/seabbs/chronodist/pull/62)).
- `simulate_chronodist()` draws each delay with `primarycensored::rpcens()`, so simulated delays follow the double censored, truncated pmf the likelihood uses.
  A new `max_delay` argument (default 30, as in `as_epidist_chronodist_model()`) truncates them (#63).
- `summarise_draws_by()` summarises all draws as one group when `by` is empty (#21).
- `chronodist_delay_draws()`, `chronodist_prob_draws()` and the new `chronodist_date_draws()` return draws in the long format of `tidybayes`, with `.chain`, `.iteration` and `.draw`.
  Delay draws carry each delay's parameters, and their means, standard deviations and optional quantiles come from `epidist::add_summaries()`.
  `chronodist_dates()` now summarises `chronodist_date_draws()`.
  New `plot_chronodist_delays()`, `plot_chronodist_probs()` and `plot_chronodist_dates()` plot the delays, the error and missingness probabilities and the corrected line list in the style of `epidist`, and the getting started vignette uses them (#41).
