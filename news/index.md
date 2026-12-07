# Changelog

## chronodist 0.1.0

This is the first version of `chronodist`. It estimates the delays
between events in an outbreak line list while allowing for dates that
are wrong, missing or not yet recorded.

`chronodist` follows the model of
[`chronofix`](https://github.com/epic-ic/chronofix) by Knock and Nash,
and keeps its model of true dates, errors and missing dates. Compared
with `chronofix` it:

- gives the date of each person’s first event a smooth curve over time
  rather than a flat prior, which reduces bias in the imputed dates when
  cases are growing or falling;
- sums out the true dates rather than sampling them, so fits are faster
  and the gap grows with the size of the line list;
- is an [`epidist`](https://epidist.epinowcast.org/) model type fitted
  with `brms`, so every delay, the error probability and the missingness
  probability take a formula. A delay can vary over time, by place or
  with any covariate, with smooths or random effects;
- lets each event have its own error and missingness probability. The
  `perror` and `pmiss` formulas apply to every event. An event’s offset,
  such as `pmissdeath ~ 1`, adds terms for that event alone, and is
  fixed at 0 unless the formula names it. The `pmiss_by_event` argument
  of development versions is removed
  ([\#272](https://github.com/seabbs/chronodist/pull/272));
- corrects for events that have not happened yet, so it can be used
  during an outbreak;
- leaves the missingness probability out of the model when no row is
  censored, as it then does not inform the delays, the error probability
  or the true dates. Naming it or one of its offsets in the formula,
  such as `pmiss ~ 1` or `pmisshosp ~ 1`, estimates it
  ([\#336](https://github.com/seabbs/chronodist/pull/336));
- chooses where a wrong date falls with an error family: uniform over
  the window (the default), a Laplace or normal kernel near the true
  date, or a mixture of these as in
  [`brms::mixture()`](https://paulbuerkner.com/brms/reference/mixture.html),
  with formulas for each kernel’s scale and mixing weight
  ([\#288](https://github.com/seabbs/chronodist/pull/288));
- returns the error kernel scales and mixing weights from
  [`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md),
  as a tibble, and plots them with
  [`plot_chronodist_probs()`](https://chronodist.epinowcast.org/reference/plot_chronodist_probs.md)
  ([\#335](https://github.com/seabbs/chronodist/pull/335)). The tibble
  always has one row per draw and event, with an `event` column, whether
  or not an event has its own offset
  ([\#362](https://github.com/epinowcast/chronodist/pull/362));
- supports any delay family that `epidist` and
  [`primarycensored`](https://primarycensored.epinowcast.org/) support,
  such as lognormal, gamma and Weibull, with a different family for each
  delay if needed;
- works with the `brms` ecosystem, so priors, posterior predictive
  checks, model comparison with `loo` and the other inference algorithms
  of `cmdstanr` are all available;
- returns draws and plots in the style of `epidist` and `tidybayes`,
  including posterior predictive draws of the recorded dates;
- returns delay draws as
  [`chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md)
  and
  [`chronodist_delay_summary_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_summary_draws.md),
  which follow
  [`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html)
  and
  [`epidist::delay_summary_draws()`](https://epidist.epinowcast.org/reference/delay_summary_draws.html)
  and keep their class through `dplyr` verbs
  ([\#323](https://github.com/seabbs/chronodist/pull/323)).

See [chronodist and
chronofix](https://samabbott.co.uk/chronodist/articles/chronofix.html)
for how the two compare, including where `chronofix` does better.

### Breaking changes

- [`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md),
  [`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md),
  [`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md)
  and
  [`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md)
  take `object`, `newdata`, `ndraws` and `...`, as `epidist`’s
  post-processing does. `...` is passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  and `ndraws` defaults to all draws. The date functions and
  [`chronodist_linelist()`](https://chronodist.epinowcast.org/reference/chronodist_linelist.md)
  take `newdata` in place of `data`, and by default use the fitted data
  with one row per individual
  ([\#388](https://github.com/epinowcast/chronodist/pull/388)).
- The draws put `.row`, `.chain`, `.iteration` and `.draw` together, and
  name the individual `id` in
  [`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md)
  and
  [`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md)
  ([\#388](https://github.com/epinowcast/chronodist/pull/388)).
- [`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md)
  always has a `pmiss` column, which holds the fixed value when the
  model fixes it
  ([\#388](https://github.com/epinowcast/chronodist/pull/388)).
- [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md)
  returns a tibble with the `epidist_data` class, and
  [`new_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/new_epidist_chronodist_model.md)
  keeps the classes it is given, as `epidist`’s constructors do
  ([\#388](https://github.com/epinowcast/chronodist/pull/388)).
- The observation date is `obs_date` in
  [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md),
  [`simulate_chronodist()`](https://chronodist.epinowcast.org/reference/simulate_chronodist.md),
  [`plot_chronodist_dates()`](https://chronodist.epinowcast.org/reference/plot_chronodist_dates.md)
  and
  [`plot_chronodist_events()`](https://chronodist.epinowcast.org/reference/plot_chronodist_events.md),
  and the model data’s column is `.obs_date`, as `epidist` names date
  arguments. `obs_date = Inf` means nothing is censored or truncated
  ([\#340](https://github.com/seabbs/chronodist/pull/340)).
- [`chronodist_prob_draws()`](https://chronodist.epinowcast.org/reference/chronodist_prob_draws.md),
  [`chronodist_root_draws()`](https://chronodist.epinowcast.org/reference/chronodist_root_draws.md),
  [`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md),
  [`chronodist_dates()`](https://chronodist.epinowcast.org/reference/chronodist_dates.md),
  [`chronodist_linelist()`](https://chronodist.epinowcast.org/reference/chronodist_linelist.md)
  and
  [`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md)
  return tibbles, as `epidist`’s post-processing does
  ([\#340](https://github.com/seabbs/chronodist/pull/340)).
- A fixed root curve is given with the new `root_curve` argument of
  [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md),
  and `primary` takes only `"curve"`, `"uniform"` or `"expgrowth"`
  ([\#325](https://github.com/seabbs/chronodist/pull/325)).

### New features

- [`brms::posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html)
  and [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) work on a
  `chronodist` fit. They give the expected number of recorded dates of
  each row ([\#388](https://github.com/epinowcast/chronodist/pull/388)).
- [`add_chronodist_delay_parameter_draws()`](https://chronodist.epinowcast.org/reference/chronodist_delay_parameter_draws.md)
  takes `newdata` first, as
  [`epidist::add_delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html)
  does ([\#388](https://github.com/epinowcast/chronodist/pull/388)).
- [`simulate_chronodist()`](https://chronodist.epinowcast.org/reference/simulate_chronodist.md)
  takes `obs_date = Inf`, which keeps every event and individual, as
  [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md)
  does ([\#367](https://github.com/epinowcast/chronodist/pull/367)).
- [`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md)
  is a generic with a `data.frame` method, as `epidist`’s model
  constructors are
  ([\#340](https://github.com/seabbs/chronodist/pull/340)).
- [`epidist_newdata()`](https://epidist.epinowcast.org/reference/epidist_newdata.html)
  has a method for the `chronodist` model,
  [`new_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/new_epidist_chronodist_model.md)
  is exported, and
  [`plot_chronodist_events()`](https://chronodist.epinowcast.org/reference/plot_chronodist_events.md)
  plots the recorded dates of each individual, as
  [`epidist::plot_events()`](https://epidist.epinowcast.org/reference/plot_events.html)
  does ([\#325](https://github.com/seabbs/chronodist/pull/325)).
- The default `max_delay` of each delay leaves out as many of its
  longest recorded delays as there are negative ones before taking the
  95th percentile, as wrong dates give both. A line list with no
  negative delays gets the same defaults as before
  ([\#332](https://github.com/seabbs/chronodist/pull/332)).

### Bug fixes

- [`simulate_chronodist()`](https://chronodist.epinowcast.org/reference/simulate_chronodist.md)
  matches named `pathway_probs` to the pathways by name, and errors when
  a name is missing or unknown. Unnamed probabilities still follow the
  order of the pathways in `delays`
  ([\#366](https://github.com/epinowcast/chronodist/pull/366)).
