# Package index

## Delays

Specifying the delays between events

- [`as_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/as_chronodist_delays.md)
  :

  Convert a `chronofix` delay map to `chronodist` delays

- [`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md)
  : Specify the delays between events in a line list

- [`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md)
  : Choose the families of the delays and of wrong dates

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

Posterior draws in tidybayes format, corrected dates and the corrected
line list

- [`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md)
  : Posterior draws of the true dates of each individual

- [`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
  : Summarise the true dates of each individual

- [`` `[`( ``*`<chronodist_delay_draws>`*`)`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md)
  [`` `names<-`( ``*`<chronodist_delay_draws>`*`)`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md)
  [`dplyr_reconstruct(`*`<chronodist_delay_draws>`*`)`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md)
  [`dplyr_row_slice(`*`<chronodist_delay_draws>`*`)`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md)
  [`dplyr_col_modify(`*`<chronodist_delay_draws>`*`)`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md)
  [`group_by(`*`<chronodist_delay_draws>`*`)`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md)
  [`ungroup(`*`<chronodist_delay_draws>`*`)`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md)
  :

  Keep the `chronodist_delay_draws` class through `dplyr` verbs

- [`chronodist_delay_parameter_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_parameter_draws.md)
  : Posterior draws of each delay's parameters

- [`chronodist_delay_summary_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_summary_draws.md)
  : Posterior draws of each delay, summarised

- [`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md)
  : Imputed line lists

- [`chronodist_predicted_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_predicted_draws.md)
  : Posterior predictive draws of the recorded dates

- [`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md)
  : Posterior draws of the error and missingness probabilities

- [`chronodist_root_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_root_draws.md)
  : Posterior draws of the root curve

- [`epidist_delay_family(`*`<chronodist_family>`*`)`](https://samabbott.co.uk/chronodist/reference/epidist_delay_family.chronodist_family.md)
  :

  The delay family of the first delay of a `chronodist` fit

## Plotting

Plots of the delays, probabilities and corrected dates

- [`plot(`*`<chronodist_delay_draws>`*`)`](https://samabbott.co.uk/chronodist/reference/plot.chronodist_delay_draws.md)
  [`autoplot(`*`<chronodist_delay_draws>`*`)`](https://samabbott.co.uk/chronodist/reference/plot.chronodist_delay_draws.md)
  : Plot posterior delay draws
- [`plot_chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_dates.md)
  : Plot corrected dates against recorded dates
- [`plot_chronodist_probs()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_probs.md)
  : Plot the error and missingness probabilities
