# chronodist (development version)

- This is the first version of `chronodist`.
  It extends the line list date correction model of `chronofix` as an `epidist` model type fitted with `brms`.
- The latent true dates and error indicators are summed out on a daily grid, so the model is fitted with Hamiltonian Monte Carlo.
- Every delay, the error probability and the missingness probability take a `brms` formula.
- Unrecorded events can be either missing or not yet happened, which corrects real-time right truncation across every delay.
- Delays can follow any family `epidist` and `primarycensored` support.
- For pathways of depth one or two in which every event below the root has at most one child, the likelihood is summed in closed form from tables built once per stratum rather than on a daily grid.
  On 500 Ebola cases with a maximum delay of 60 days this cuts the time per gradient from 35 ms to 2.5 ms.
  It also makes the Stan likelihood agree with the R reference in retrospective fits and when the observation time is past the end of the grid.
  Other trees still use the grid ([#64](https://github.com/seabbs/chronodist/pull/64)).
- Delay pmfs are built from the `primarycensored` log CDFs with guards in the upper tail, so a model with long delays no longer fails at initialisation with a NaN log density when using `primarycensored` 1.6.0 (#52).
