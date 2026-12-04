# Changelog

## chronodist (development version)

- This is the first version of `chronodist`. It extends the line list
  date correction model of `chronofix` as an `epidist` model type fitted
  with `brms`.
- The latent true dates and error indicators are summed out on a daily
  grid, so the model is fitted with Hamiltonian Monte Carlo.
- Every delay, the error probability and the missingness probability
  take a `brms` formula.
- Unrecorded events can be either missing or not yet happened, which
  corrects real-time right truncation across every delay.
- Delays can follow any family `epidist` and `primarycensored` support.
- Delay pmfs are built from the `primarycensored` log CDFs with guards
  in the upper tail, so a model with long delays no longer fails at
  initialisation with a NaN log density when using `primarycensored`
  1.6.0 ([\#52](https://github.com/seabbs/chronodist/issues/52)).
