# Summarise the true dates of each individual

Summarises the same samples as
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md).
This gives the same outputs as `chronofix`: the posterior probability
that each recorded date is wrong and a posterior for every true date,
including those that are missing or wrong. In a real-time fit it also
gives the probability that an unrecorded event has already happened.

## Usage

``` r
chronodist_dates(fit, data, ndraws = 100, thresholds = c(0.05, 0.5, 0.95))
```

## Arguments

- fit:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- data:

  The `epidist_chronodist_model` the model was fitted to, with one row
  per individual. `fit$data` is aggregated to unique patterns, so pass
  the data from
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
  instead.

- ndraws:

  Number of posterior draws to use.

- thresholds:

  Posterior error probabilities above which a recorded date is a
  possible, likely and highly likely error, as in `chronofix`.

## Value

A data frame with one row per individual and event in their group,
giving the recorded date, the posterior probability it is wrong
(`p_error`), the probability the event has happened by the observation
time (`p_happened`, one without `obs_time`), the posterior mode and 95%
interval of the true date, and a `status`. In a real-time fit the true
date of an unrecorded event is summarised over the draws in which it has
happened by the observation time, so an imputed date is never after it.
It is `NA` if the event has not happened in any draw.

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md),
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md),
[`chronodist_prob_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_prob_draws.md),
[`chronodist_root_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_root_draws.md)

## Examples

``` r
# \dontrun{
delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_chronodist(
  100, delays,
  mean = c(3, 5), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
data <- as_epidist_chronodist_model(sim$observed, delays)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal(),
  chains = 2, cores = 2, refresh = 0
)
#> Aggregated 100 individuals to 65 unique patterns.
#> Compiling Stan program...
#> Error in compileCode(f, code, language = language, verbose = verbose): el, BaseRNG>::T(stan::mcmc::dense_e_point&) [with Model = model1d0a45df64b5__namespace::model1d0a45df64b5_; BaseRNG = boost::random::additive_combine_engine<boost::random::linear_congruential_engine<unsigned int, 40014, 0, 2147483563>, boost::random::linear_congruential_engine<unsigned int, 40692, 0, 2147483399> >]’
#>    22 |     return 0.5 * z.p.transpose() * z.inv_e_metric_ * z.p;
#>       |            ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~^~~~~
#> /home/runner/work/_temp/Library/StanHeaders/include/src/stan/mcmc/hmc/hamiltonians/dense_e_metric.hpp:21:10:   required from here
#>    21 |   double T(dense_e_point& z) {
#>       |          ^
#> /home/runner/work/_temp/Library/RcppEigen/include/Eigen/src/Core/DenseCoeffsBase.h:62:7: warning: ignoring attributes on template argument ‘Eigen::internal::packet_traits<double>::type’ {aka ‘__m256d’} [-Wignored-attributes]
#>    62 |       PacketReturnType;
#>       |       ^~~~~~~~~~~~~~~~
#> make: *** [/opt/R/4.6.2/lib/R/etc/Makeconf:199: file1d0a35153de3.o] Error 1
#> Error in sink(type = "output"): invalid connection
head(chronodist_dates(fit, data))
#> Error: object 'fit' not found
# }
```
