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
- Delays can follow any family `epidist` and `primarycensored` support.
- Delay pmfs are built from the `primarycensored` log CDFs with guards
  in the upper tail, so a model with long delays no longer fails at
  initialisation with a NaN log density when using `primarycensored`
  1.6.0 ([\#52](https://github.com/seabbs/chronodist/issues/52)).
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
