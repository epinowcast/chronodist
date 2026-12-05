# Plot corrected dates against recorded dates

A timeline of the corrected line list, with one row per individual and
points coloured by event. Recorded dates kept as they are are filled
circles. A likely error is a grey cross at its recorded date with an
arrow to its estimate. Imputed dates are triangles. Estimates have thin
95% intervals. Events that have probably not happened yet are open
triangles at the observation time, when it is given.

## Usage

``` r
plot_chronodist_dates(dates, ids = NULL, n = 30, obs_time = NULL)
```

## Arguments

- dates:

  Output of
  [`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md).

- ids:

  Individuals to show. Defaults to those with a likely error.

- n:

  Maximum number of individuals to show.

- obs_time:

  Optional observation time, drawn as a dashed line.

## Value

A `ggplot` object.

## See also

Other plot:
[`plot_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/plot_chronodist_delays.md),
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
#> Aggregated 100 individuals to 63 unique patterns.
#> Compiling Stan program...
#> Error in compileCode(f, code, language = language, verbose = verbose): del, BaseRNG>::T(stan::mcmc::dense_e_point&) [with Model = model1d375efcc2a2__namespace::model1d375efcc2a2_; BaseRNG = boost::random::additive_combine_engine<boost::random::linear_congruential_engine<unsigned int, 40014, 0, 2147483563>, boost::random::linear_congruential_engine<unsigned int, 40692, 0, 2147483399> >]’
#>    22 |     return 0.5 * z.p.transpose() * z.inv_e_metric_ * z.p;
#>       |            ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~^~~~~
#> /home/runner/work/_temp/Library/StanHeaders/include/src/stan/mcmc/hmc/hamiltonians/dense_e_metric.hpp:21:10:   required from here
#>    21 |   double T(dense_e_point& z) {
#>       |          ^
#> /home/runner/work/_temp/Library/RcppEigen/include/Eigen/src/Core/DenseCoeffsBase.h:62:7: warning: ignoring attributes on template argument ‘Eigen::internal::packet_traits<double>::type’ {aka ‘__m256d’} [-Wignored-attributes]
#>    62 |       PacketReturnType;
#>       |       ^~~~~~~~~~~~~~~~
#> make: *** [/opt/R/4.6.2/lib/R/etc/Makeconf:199: file1d37f343096.o] Error 1
#> Error in sink(type = "output"): invalid connection
plot_chronodist_dates(chronodist_dates(fit, data))
#> Error: object 'fit' not found
# }
```
