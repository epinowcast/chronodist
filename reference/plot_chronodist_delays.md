# Plot the posterior delay distributions

Plots each delay's continuous density, before daily censoring, in one
panel per delay and pathway. Each panel is drawn by `epidist`'s
`autoplot()` method for delay draws (`type = "delay"`), so it has the
same style and arguments as other `epidist` models.

## Usage

``` r
plot_chronodist_delays(
  draws,
  true_values = NULL,
  by = NULL,
  ndraws = NULL,
  probs = c(0.05, 0.95),
  max_delay = NULL
)
```

## Arguments

- draws:

  Output of
  [`chronodist_delay_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_delay_draws.md).

- true_values:

  Optional data frame with columns `delay`, `mean` and `sd`, such as the
  values used to simulate the data. The true density is drawn as a
  dashed line in every panel, in the family of the fitted delay.

- by:

  Optional columns of `draws` to colour by. Defaults to `.row` when
  `draws` has more than one row of `newdata`.

- ndraws:

  Number of draws to show as lines. `NULL`, the default, shows the
  median and a credible interval instead.

- probs:

  Lower and upper quantiles of the credible interval.

- max_delay:

  Largest delay to show. Defaults to the posterior median of each
  delay's 99th percentile.

## Value

A `ggplot` object.

## See also

Other plot:
[`plot_chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_dates.md),
[`plot_chronodist_probs()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_probs.md)

## Examples

``` r
# \dontrun{
# Fitting compiles a Stan model, so this is not run on CRAN.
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
#> Aggregated 99 individuals to 63 unique patterns.
#> Compiling Stan program...
#> Error in compileCode(f, code, language = language, verbose = verbose): el, BaseRNG>::T(stan::mcmc::dense_e_point&) [with Model = model1c816ad58d12__namespace::model1c816ad58d12_; BaseRNG = boost::random::additive_combine_engine<boost::random::linear_congruential_engine<unsigned int, 40014, 0, 2147483563>, boost::random::linear_congruential_engine<unsigned int, 40692, 0, 2147483399> >]’
#>    22 |     return 0.5 * z.p.transpose() * z.inv_e_metric_ * z.p;
#>       |            ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~^~~~~
#> /home/runner/work/_temp/Library/StanHeaders/include/src/stan/mcmc/hmc/hamiltonians/dense_e_metric.hpp:21:10:   required from here
#>    21 |   double T(dense_e_point& z) {
#>       |          ^
#> /home/runner/work/_temp/Library/RcppEigen/include/Eigen/src/Core/DenseCoeffsBase.h:62:7: warning: ignoring attributes on template argument ‘Eigen::internal::packet_traits<double>::type’ {aka ‘__m256d’} [-Wignored-attributes]
#>    62 |       PacketReturnType;
#>       |       ^~~~~~~~~~~~~~~~
#> make: *** [/opt/R/4.6.2/lib/R/etc/Makeconf:199: file1c8125809c05.o] Error 1
#> Error in sink(type = "output"): invalid connection
plot_chronodist_delays(chronodist_delay_draws(fit))
#> Error: object 'fit' not found
# }
```
