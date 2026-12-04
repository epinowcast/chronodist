
# Line list date correction and delay estimation with `epidist`

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/seabbs/chronodist/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/seabbs/chronodist/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/seabbs/chronodist/branch/main/graph/badge.svg)](https://app.codecov.io/gh/seabbs/chronodist)
[![MIT
license](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/seabbs/chronodist/blob/main/LICENSE.md)
<!-- badges: end -->

## Summary

Estimates delay distributions between several events in an
epidemiological line list while allowing for recorded dates that are
wrong and dates that are missing. It follows the model of ‘chronofix’
(Knock and Nash) but marginalises the latent true dates and error
indicators so the model is fitted through ‘epidist’ and ‘brms’, giving
every delay, the error probability and the missingness probability a
‘brms’ formula. Unlike ‘chronofix’ it accounts for real-time right
truncation across every delay, separating events that are missing from
events that have not happened yet, and uses the censored delay
distributions of ‘primarycensored’.

`chronodist` builds on
[`chronofix`](https://github.com/epic-ic/chronofix) by Knock and Nash.
It keeps the `chronofix` model of true dates, errors and missing dates,
and adds `brms` formulas, more delay families and real-time truncation
through [`epidist`](https://epidist.epinowcast.org/) and
[`primarycensored`](https://primarycensored.epinowcast.org/).

## Quickstart

``` r
library(chronodist)
library(epidist)

delays <- chronodist_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  family = "gamma"
)
sim <- simulate_chronodist(
  200, delays, mean = c(4, 6, 10), sd = c(2, 3, 5),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-31")
)
data <- as_epidist_chronodist_model(sim$observed, delays)
fit <- epidist(
  data, family = Gamma(link = "log"), backend = "cmdstanr"
)
chronodist_delay_draws(fit)
dates <- chronodist_dates(fit, data)
chronodist_linelist(dates)
```

## Installation

<details>

<summary>Installing the package</summary>

Install the development version from GitHub with the [`pak`
package](https://pak.r-lib.org/):

``` r
pak::pak("seabbs/chronodist")
```

</details>

<details>

<summary>Installing CmdStan</summary>

`chronodist` loads the `primarycensored` Stan functions, which compile
with `cmdstanr`. Install
[CmdStan](https://mc-stan.org/users/interfaces/cmdstan) through the
[`cmdstanr` package](https://mc-stan.org/cmdstanr/):

``` r
install.packages(
  "cmdstanr",
  repos = c("https://stan-dev.r-universe.dev", getOption("repos"))
)
cmdstanr::install_cmdstan()
```

</details>

## Resources

<details>

<summary>Organisation Website</summary>

Our [organisation website](https://www.epinowcast.org/) includes links
to other resources, [guest posts](https://www.epinowcast.org/blog.html),
and [seminar schedule](https://www.epinowcast.org/seminars.html) for
both upcoming and past recordings.

</details>

<details>

<summary>Community Forum</summary>

Our [community forum](https://community.epinowcast.org/) has areas for
[question and answer](https://community.epinowcast.org/c/interface/15)
and [considering new methods and
tools](https://community.epinowcast.org/c/projects/11), among others.

</details>

## Contributing

We welcome contributions and new contributors. Please check and add to
the [issues](https://github.com/seabbs/chronodist/issues), and/or add a
[pull request](https://github.com/seabbs/chronodist/pulls). See our
[contributing
guide](https://github.com/epinowcast/.github/blob/main/CONTRIBUTING.md)
for more information.

### Code of Conduct

Please note that the `chronodist` project is released with a
[Contributor Code of
Conduct](https://github.com/epinowcast/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.

## Citation

If you use `chronodist` in your work, please cite it using
`citation("chronodist")`. Please also cite `chronofix`, whose model it
extends, and `epidist` and `primarycensored`, on which it is built.
