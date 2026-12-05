# Posterior draws of each delay's parameters, mean and standard deviation

Evaluates every delay's distributional parameters for the rows of
`newdata`. The mean, standard deviation and any quantiles of each
(untruncated) delay distribution are added with
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html),
as for other `epidist` models.

## Usage

``` r
chronodist_delay_draws(fit, newdata = NULL, ndraws = NULL, probs = NULL)
```

## Arguments

- fit:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_chronodist_model`.

- newdata:

  Rows to evaluate the parameters at. Defaults to the first row of the
  fitted data, which is enough for an intercept-only model.

- ndraws:

  Number of posterior draws. `NULL` uses all of them.

- probs:

  Optional quantiles of each delay to add, passed to
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
  A column `q50` holds the median, for example.

## Value

A data frame with columns `.row` (the row of `newdata`), `.chain`,
`.iteration`, `.draw`, `delay`, `from`, `to`, `pathway`, `family`, the
delay's distributional parameters in the family's own names (for example
`mu` and `sigma`), `mean`, `sd` and any quantiles. Parameters a delay's
family does not have are `NA`.

## Details

The draws are in the long format of `tidybayes`, with one row per draw,
row of `newdata` and delay, so they work with `tidybayes` and `ggdist`
summaries such as
[`ggdist::median_qi()`](https://mjskay.github.io/ggdist/reference/point_interval.html).

## See also

Other postprocess:
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md),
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
#> Aggregated 100 individuals to 63 unique patterns.
#> Compiling Stan program...
#> Error in compileCode(f, code, language = language, verbose = verbose): el, BaseRNG>::T(stan::mcmc::dense_e_point&) [with Model = model1d3713e7078c__namespace::model1d3713e7078c_; BaseRNG = boost::random::additive_combine_engine<boost::random::linear_congruential_engine<unsigned int, 40014, 0, 2147483563>, boost::random::linear_congruential_engine<unsigned int, 40692, 0, 2147483399> >]’
#>    22 |     return 0.5 * z.p.transpose() * z.inv_e_metric_ * z.p;
#>       |            ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~^~~~~
#> /home/runner/work/_temp/Library/StanHeaders/include/src/stan/mcmc/hmc/hamiltonians/dense_e_metric.hpp:21:10:   required from here
#>    21 |   double T(dense_e_point& z) {
#>       |          ^
#> /home/runner/work/_temp/Library/RcppEigen/include/Eigen/src/Core/DenseCoeffsBase.h:62:7: warning: ignoring attributes on template argument ‘Eigen::internal::packet_traits<double>::type’ {aka ‘__m256d’} [-Wignored-attributes]
#>    62 |       PacketReturnType;
#>       |       ^~~~~~~~~~~~~~~~
#> make: *** [/opt/R/4.6.2/lib/R/etc/Makeconf:199: file1d3741918c83.o] Error 1
#> Error in sink(type = "output"): invalid connection
draws <- chronodist_delay_draws(fit, ndraws = 100)
#> Error: object 'fit' not found
head(draws)
#> Error: object 'draws' not found
# }
```
