# Package index

## Delays

Specifying the delays between events

- [`as_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/as_chronodist_delays.md)
  :

  Convert a `chronofix` delay map to `chronodist` delays

- [`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md)
  : Specify the delays between events in a line list

## Data preparation

Preparing a line list for the model

- [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
  :

  Prepare a multi-event line list for the `chronodist` model

- [`is_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/is_epidist_chronodist_model.md)
  :

  Check if an object is an `epidist_chronodist_model`

## Simulation

- [`simulate_chronodist()`](https://samabbott.co.uk/chronodist/reference/simulate_chronodist.md)
  : Simulate a multi-event line list with errors, missingness and
  truncation

## Post-processing

Delay estimates, corrected dates and the corrected line list

- [`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
  : Reconstruct the true dates of each individual
- [`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md)
  : Posterior draws of each delay's mean and standard deviation
- [`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md)
  : A corrected line list
- [`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md)
  : Posterior draws of the error and missingness probabilities
- [`summarise_draws_by()`](https://samabbott.co.uk/chronodist/reference/summarise_draws_by.md)
  : Summarise draws of delays or other quantities
