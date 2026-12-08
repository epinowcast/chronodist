# The `chronodist` model as an `epidist` model type

`chronodist` registers a model for line lists with several event dates
per individual as an
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
model type. The model follows `chronofix`. True event dates are linked
by delays on a tree. A recorded date is wrong with probability `perror`,
in which case its error family sets where it falls (see
[`chronodist_family()`](https://chronodist.epinowcast.org/reference/chronodist_family.md)).
Dates may be missing. Rather than sampling the true dates and error
indicators, the likelihood sums over them, in closed form for trees of
depth one or two and on a daily grid otherwise, so the model can be
fitted by `brms` with Hamiltonian Monte Carlo.

## Details

The distributional parameters are, for each delay, its location and
second parameter (see
[`chronodist_delays()`](https://chronodist.epinowcast.org/reference/chronodist_delays.md)),
`perror` and `pmiss` (logit link), an offset to each for every event,
`perror<event>` and `pmiss<event>` (identity link, on the logit scale),
the parameters of the error family (`errorscale`, `errorsd` and the
mixing weights `errortheta<family>`, see
[`chronodist_family()`](https://chronodist.epinowcast.org/reference/chronodist_family.md)),
`pgrowth` (identity link, with `primary = "expgrowth"`) and `lroot`, the
log root curve (with `primary = "curve"`). Each takes a `brms` formula,
for example `brms::bf(mu ~ 1, muhd ~ age, perror ~ site)`. The `perror`
and `pmiss` formulas apply to every event. An offset's formula adds
terms for its event alone, for example
`brms::bf(mu ~ 1, pmiss ~ site, pmisshosp ~ age)`. An offset is fixed at
`0` unless the formula names it.

Every delay is discretised to daily dates with the double censored
distributions of `primarycensored`, truncated at `max_delay`. Chaining
daily distributions through an unrecorded intermediate event ignores the
time within that day, which is an approximation.

## See also

Other chronodist_model:
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md),
[`assert_epidist.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/assert_epidist.epidist_chronodist_model.md),
[`epidist_family_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_family_model.epidist_chronodist_model.md),
[`epidist_fit_args.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_fit_args.epidist_chronodist_model.md),
[`epidist_formula_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_formula_model.epidist_chronodist_model.md),
[`epidist_model_prior.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_model_prior.epidist_chronodist_model.md),
[`epidist_newdata.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_newdata.epidist_chronodist_model.md),
[`epidist_stancode.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_stancode.epidist_chronodist_model.md),
[`epidist_transform_data_model.epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/epidist_transform_data_model.epidist_chronodist_model.md),
[`is_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/is_epidist_chronodist_model.md),
[`new_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/new_epidist_chronodist_model.md)
