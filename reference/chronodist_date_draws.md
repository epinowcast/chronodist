# Posterior draws of the true dates of each individual

For each posterior draw, samples each individual's true event dates and
whether each recorded date is wrong, given the delays, error and
missingness probabilities of that draw. The draws are in the long format
of `tidybayes`.
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
summarises the same samples.

## Usage

``` r
chronodist_date_draws(fit, data, ndraws = 100)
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

## Value

A data frame with one row per individual, event in their group and draw.
Columns are `.row`, `id`, `pathway`, `event`, `.chain`, `.iteration`,
`.draw`, the `recorded` date, the sampled true `date` and `error`,
whether the recorded date is wrong in that draw (`NA` if it is
unrecorded). In a real-time fit a true date after the observation time
means the event has not happened yet.

## See also

Other postprocess:
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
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
#> Error in compileCode(f, code, language = language, verbose = verbose): el, BaseRNG>::T(stan::mcmc::dense_e_point&) [with Model = model1c81389f0f32__namespace::model1c81389f0f32_; BaseRNG = boost::random::additive_combine_engine<boost::random::linear_congruential_engine<unsigned int, 40014, 0, 2147483563>, boost::random::linear_congruential_engine<unsigned int, 40692, 0, 2147483399> >]’
#>    22 |     return 0.5 * z.p.transpose() * z.inv_e_metric_ * z.p;
#>       |            ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~^~~~~
#> /home/runner/work/_temp/Library/StanHeaders/include/src/stan/mcmc/hmc/hamiltonians/dense_e_metric.hpp:21:10:   required from here
#>    21 |   double T(dense_e_point& z) {
#>       |          ^
#> /home/runner/work/_temp/Library/RcppEigen/include/Eigen/src/Core/DenseCoeffsBase.h:62:7: warning: ignoring attributes on template argument ‘Eigen::internal::packet_traits<double>::type’ {aka ‘__m256d’} [-Wignored-attributes]
#>    62 |       PacketReturnType;
#>       |       ^~~~~~~~~~~~~~~~
#> make: *** [/opt/R/4.6.2/lib/R/etc/Makeconf:199: file1c8153d31e3d.o] Error 1
#> Error in sink(type = "output"): invalid connection
head(chronodist_date_draws(fit, data, ndraws = 20))
#> Error: object 'fit' not found
# }
```
