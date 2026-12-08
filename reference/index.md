# Package index

## Data preparation

### Delays

Functions for specifying the delays between events

- [`as_chronodist_delays()`](https://chronodist.epinowcast.org/reference/as_chronodist_delays.md)
  :

  Convert a `chronofix` delay map to `chronodist` delays

- [`chronodist_delays()`](https://chronodist.epinowcast.org/reference/chronodist_delays.md)
  : Specify the delays between events in a line list

## Models

### chronodist model

Preparing a line list for the model, and the model’s methods for the
`epidist` generics

- [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md)
  :

  Prepare a multi-event line list for the `chronodist` model

- [`assert_epidist(`*`<epidist_chronodist_model>`*`)`](https://chronodist.epinowcast.org/reference/assert_epidist.epidist_chronodist_model.md)
  :

  Check an `epidist_chronodist_model` object

- [`chronodist-model`](https://chronodist.epinowcast.org/reference/chronodist-model.md)
  :

  The `chronodist` model as an `epidist` model type

- [`epidist_family_model(`*`<epidist_chronodist_model>`*`)`](https://chronodist.epinowcast.org/reference/epidist_family_model.epidist_chronodist_model.md)
  :

  Create the model-specific component of the `chronodist` custom family

- [`epidist_fit_args(`*`<epidist_chronodist_model>`*`)`](https://chronodist.epinowcast.org/reference/epidist_fit_args.epidist_chronodist_model.md)
  :

  Default initial values for a `chronodist` fit

- [`epidist_formula_model(`*`<epidist_chronodist_model>`*`)`](https://chronodist.epinowcast.org/reference/epidist_formula_model.epidist_chronodist_model.md)
  :

  Define the model-specific component of the `chronodist` custom formula

- [`epidist_model_prior(`*`<epidist_chronodist_model>`*`)`](https://chronodist.epinowcast.org/reference/epidist_model_prior.epidist_chronodist_model.md)
  :

  Default priors for the `chronodist` model

- [`epidist_newdata(`*`<epidist_chronodist_model>`*`)`](https://chronodist.epinowcast.org/reference/epidist_newdata.epidist_chronodist_model.md)
  :

  Build `newdata` for the `chronodist` model

- [`epidist_stancode(`*`<epidist_chronodist_model>`*`)`](https://chronodist.epinowcast.org/reference/epidist_stancode.epidist_chronodist_model.md)
  :

  The `chronodist` likelihood as Stan code for `brms`

- [`epidist_transform_data_model(`*`<epidist_chronodist_model>`*`)`](https://chronodist.epinowcast.org/reference/epidist_transform_data_model.epidist_chronodist_model.md)
  :

  Transform data for the `chronodist` model

- [`is_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/is_epidist_chronodist_model.md)
  :

  Check if an object is an `epidist_chronodist_model`

- [`new_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/new_epidist_chronodist_model.md)
  :

  Class constructor for `epidist_chronodist_model` objects

## Model fitting

### Postprocess

Posterior draws in `tidybayes` format, corrected dates and the corrected
line list

- [`chronodist_check_fit()`](https://chronodist.epinowcast.org/reference/chronodist_check_fit.md)
  : Check a fit for a chain that treats every date as wrong

- [`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md)
  : Posterior draws of the true dates of each individual

- [`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md)
  : Summarise the true dates of each individual

- [`` `[`( ``*`<chronodist_delay_draws>`*`)`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md)
  [`` `names<-`( ``*`<chronodist_delay_draws>`*`)`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md)
  [`dplyr_reconstruct(`*`<chronodist_delay_draws>`*`)`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md)
  [`dplyr_row_slice(`*`<chronodist_delay_draws>`*`)`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md)
  [`dplyr_col_modify(`*`<chronodist_delay_draws>`*`)`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md)
  [`group_by(`*`<chronodist_delay_draws>`*`)`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md)
  [`ungroup(`*`<chronodist_delay_draws>`*`)`](https://chronodist.epinowcast.org/reference/chronodist_delay_draws.md)
  :

  Keep the `chronodist_delay_draws` class through `dplyr` verbs

- [`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md)
  [`add_chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md)
  : Posterior draws of each delay's parameters

- [`chronodist_delay_summary_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_summary_draws.md)
  : Posterior draws of each delay, summarised

- [`chronodist_linelist()`](https://chronodist.epinowcast.org/reference/chronodist_linelist.md)
  : Imputed line lists

- [`chronodist_pathway_draws()`](https://chronodist.epinowcast.org/reference/chronodist_pathway_draws.md)
  : Posterior draws of the pathway probabilities

- [`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md)
  : Posterior predictive draws of the recorded dates

- [`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md)
  : Posterior draws of the error and missingness probabilities

- [`chronodist_root_draws()`](https://chronodist.epinowcast.org/reference/chronodist_root_draws.md)
  : Posterior draws of the root curve

- [`epidist_delay_family(`*`<chronodist_family>`*`)`](https://chronodist.epinowcast.org/reference/epidist_delay_family.chronodist_family.md)
  :

  The delay family of the first delay of a `chronodist` fit

## Plotting

### Plotting

Functions for plotting the delays, probabilities and corrected dates

- [`plot(`*`<chronodist_delay_draws>`*`)`](https://chronodist.epinowcast.org/reference/plot.chronodist_delay_draws.md)
  [`autoplot(`*`<chronodist_delay_draws>`*`)`](https://chronodist.epinowcast.org/reference/plot.chronodist_delay_draws.md)
  : Plot posterior delay draws
- [`plot_chronodist_dates()`](https://chronodist.epinowcast.org/reference/plot_chronodist_dates.md)
  : Plot corrected dates against recorded dates
- [`plot_chronodist_events()`](https://chronodist.epinowcast.org/reference/plot_chronodist_events.md)
  : Plot the recorded dates of each individual
- [`plot_chronodist_probs()`](https://chronodist.epinowcast.org/reference/plot_chronodist_probs.md)
  : Plot the error and missingness probabilities

## Model specification

### Family

Functions for specifying the delay and error families

- [`chronodist_family()`](https://chronodist.epinowcast.org/reference/chronodist_family.md)
  : Choose the families of the delays and of wrong dates

## Simulation and Data

### Simulation

Tools for simulating line lists

- [`simulate_chronodist()`](https://chronodist.epinowcast.org/reference/simulate_chronodist.md)
  : Simulate a multi-event line list with errors, missingness, censoring
  and truncation
