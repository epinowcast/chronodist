
# chronodist <a href="https://samabbott.co.uk/chronodist/"><img src="man/figures/logo.png" align="right" height="139" alt="chronodist website" /></a>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/seabbs/chronodist/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/seabbs/chronodist/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/seabbs/chronodist/branch/main/graph/badge.svg)](https://app.codecov.io/gh/seabbs/chronodist)

[![MIT
license](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/seabbs/chronodist/blob/main/LICENSE)
[![GitHub
contributors](https://img.shields.io/github/contributors/seabbs/chronodist)](https://github.com/seabbs/chronodist/graphs/contributors)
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

## Why chronodist?

- Line list dates are often wrong, and a few wrong dates can pull a
  delay estimate a long way.
- Missing dates throw away the other dates recorded for the same person
  unless the model can impute them.
- During an outbreak the long delays have not finished yet, so naive
  estimates are too short.
- Each person’s dates depend on one another through several delays, so
  they are best corrected together.
- Delays, errors and missingness often vary by place, time or age, which
  `brms` formulas can express.

## Quickstart

To learn more about `chronodist` we recommend reading the articles in
this order:

- To fit your first model, [getting
  started](https://samabbott.co.uk/chronodist/articles/chronodist.html).
- For the likelihood and how it compares with `chronofix`, [the
  chronodist
  model](https://samabbott.co.uk/chronodist/articles/model.html).
- For a worked example on real data, [the Ebola line list compared with
  `chronofix`](https://samabbott.co.uk/chronodist/articles/ebola.html).

## Example

We simulate 300 people on two pathways with errors, missing dates and an
observation date part way through the outbreak. We then fit the model
and flag the recorded dates that are likely to be wrong. The fit takes a
few minutes, and its sampler output is hidden here.

``` r
library(chronodist)
set.seed(1)
delays <- chronodist_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  pathway = list(c("community", "hospital"), "hospital", "hospital")
)
sim <- simulate_chronodist(
  300, delays,
  mean = c(3, 4, 8), sd = c(2, 2, 4),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
  growth = 0.02, prop_missing = 0.2, prob_error = 0.05,
  obs_time = as.Date("2025-03-01")
)
data <- as_epidist_chronodist_model(
  sim$observed, delays,
  pathway = "pathway", obs_time = as.Date("2025-03-01"), max_delay = 25,
  id = "id"
)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal(),
  backend = "cmdstanr", chains = 2, cores = 2, iter = 1000, refresh = 0
)
```

The fit recovers the delays and the error and missingness probabilities
used to simulate the data.

``` r
summarise_draws_by(chronodist_delay_draws(fit), by = "delay")
            delay variable estimate     q2.5      q50    q97.5
1   hosp to death     mean 8.150701 7.118089 8.076015 9.532107
2   hosp to death       sd 3.953672 2.822368 3.855453 5.784554
3   onset to hosp     mean 4.045028 3.607920 4.022344 4.613702
4   onset to hosp       sd 2.062049 1.569978 2.022073 2.821699
5 onset to report     mean 2.814836 2.550114 2.805520 3.146894
6 onset to report       sd 1.764096 1.398585 1.736606 2.269181
summarise_draws_by(
  chronodist_prob_draws(fit),
  vars = c("perror", "pmiss"), by = ".row"
)[1:2, ]
  .row variable   estimate       q2.5        q50      q97.5
1    1   perror 0.04524257 0.02865834 0.04468152 0.06567565
2    1    pmiss 0.23777754 0.20557924 0.23729058 0.27235949
```

`chronodist_dates()` gives each recorded date’s probability of being
wrong, and `chronodist_linelist()` turns this into a corrected line
list.

``` r
dates <- chronodist_dates(fit, data)
head(chronodist_linelist(dates))
   id   pathway      onset   onset_status     report   report_status       hosp
1   1 community 2025-02-19 Possible error 2025-02-22 Imputed missing       <NA>
3   2  hospital 2025-02-14        Correct 2025-02-16 Imputed missing 2025-02-20
7   3  hospital 2025-02-04        Correct 2025-02-08         Correct 2025-02-14
11  4  hospital 2025-01-10        Correct 2025-01-12         Correct 2025-01-14
15  5  hospital 2025-02-22        Correct 2025-02-24         Correct 2025-02-24
19  6 community 2025-01-11 Possible error 2025-01-13 Imputed missing       <NA>
       hosp_status      death        death_status
1             <NA>       <NA>                <NA>
3          Correct 2025-03-01             Correct
7          Correct 2025-02-22             Correct
11         Correct 2025-01-21     Imputed missing
15 Imputed missing 2025-03-01 Highly likely error
19            <NA>       <NA>                <NA>
```

The [getting started
vignette](https://samabbott.co.uk/chronodist/articles/chronodist.html)
builds this step by step and checks the flagged dates against the
simulated errors.

## Installation

<details>

<summary>

Installing the package
</summary>

Install the development version from GitHub with the [`pak`
package](https://pak.r-lib.org/).

``` r
pak::pak("seabbs/chronodist") # nolint: nonportable_path_linter.
```

This also installs `epidist`, `brms` and `primarycensored`.

You can install a specific commit or tag in the same way, for example to
try an unreleased feature.

``` r
pak::pak("seabbs/chronodist@main") # nolint: nonportable_path_linter.
```

Replace `main` with the commit or tag you need.

</details>

<details>

<summary>

Installing CmdStan
</summary>

`chronodist` fits its models with `brms` through `epidist`. We recommend
the `cmdstanr` backend, which needs
[CmdStan](https://mc-stan.org/users/interfaces/cmdstan) and a working
C++ toolchain. See the [*Getting started with
`cmdstanr`*](https://mc-stan.org/cmdstanr/articles/cmdstanr.html)
vignette for details. The brief version is:

``` r
install.packages(
  "cmdstanr",
  repos = c("https://stan-dev.r-universe.dev", getOption("repos"))
)
cmdstanr::install_cmdstan()
```

CmdStan only needs installing once per machine.

</details>

## Related packages

- [`epidist`](https://epidist.epinowcast.org/) fits single delay
  distributions with `brms`, and `chronodist` is an `epidist` model
  type.
- [`primarycensored`](https://primarycensored.epinowcast.org/) provides
  the double censored delay distributions `chronodist` uses for daily
  dates.
- [`chronofix`](https://github.com/epic-ic/chronofix) is the model
  `chronodist` follows, fitted by data augmentation rather than through
  `brms`.
- [`EpiNow2`](https://epiforecasts.io/EpiNow2/) estimates reproduction
  numbers and can take the delays `chronodist` estimates as inputs.
- [`cfrnow`](https://github.com/epiforecasts/cfrnow) estimates the case
  fatality ratio in real time from a line list.

## Resources

<details>

<summary>

Organisation website
</summary>

The [epinowcast website](https://www.epinowcast.org/) links to related
packages, [blog posts](https://www.epinowcast.org/blog.html) and
[seminars](https://www.epinowcast.org/seminars.html).

</details>

<details>

<summary>

Community forum
</summary>

The [epinowcast community forum](https://community.epinowcast.org/) has
areas for [questions and
answers](https://community.epinowcast.org/c/interface/15) and [new
methods and tools](https://community.epinowcast.org/c/projects/11).

</details>

## Contributing

We welcome contributions and new contributors. Please check and add to
the [issues](https://github.com/seabbs/chronodist/issues), or open a
[pull request](https://github.com/seabbs/chronodist/pulls). See the
epinowcast [contributing
guide](https://github.com/epinowcast/.github/blob/main/CONTRIBUTING.md)
for more information.

### How to make a bug report or feature request

Please briefly describe your problem and the output you expect in an
[issue](https://github.com/seabbs/chronodist/issues). If you have a
question, please ask on the [forum](https://community.epinowcast.org/)
instead.

### Code of Conduct

Please note that `chronodist` is released with a [Contributor Code of
Conduct](https://github.com/epinowcast/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.

## Sources

- The model of true dates, wrong dates and missing dates is that of
  [`chronofix`](https://github.com/epic-ic/chronofix) by Ed Knock and
  Rebecca Nash. `chronodist` sums out the latent dates that `chronofix`
  samples, and adds real-time truncation, formulas and more delay
  families.
- The daily delay distributions come from
  [`primarycensored`](https://primarycensored.epinowcast.org/), and the
  model is fitted as an [`epidist`](https://epidist.epinowcast.org/)
  model through [`brms`](https://paulbuerkner.com/brms/).
- The convolution in the Stan likelihood follows the dot-product
  convolution of
  [`EpiNow2`](https://github.com/epiforecasts/EpiNow2/blob/v1.9.0/inst/stan/functions/convolve.stan).
- The Ebola comparison uses the data and settings of
  [chronofix-analysis](https://github.com/epic-ic/chronofix-analysis),
  from the line list compiled by the WHO Ebola Response Team (Garske *et
  al.*, 2017).

## Citation

If you use `chronodist` in your work, please consider citing it using
`citation("chronodist")`.

<details>

<summary>

Package citation information
</summary>

``` r
citation("chronodist")
To cite package 'chronodist' in publications use:

  Abbott S (2026). _chronodist: Line List Date Correction and Delay
  Estimation with 'epidist'_. <https://github.com/seabbs/chronodist>.

A BibTeX entry for LaTeX users is

  @Manual{,
    title = {chronodist: Line List Date Correction and Delay Estimation with 'epidist'},
    author = {Sam Abbott},
    year = {2026},
    url = {https://github.com/seabbs/chronodist},
  }
```

</details>

If using our methodology, or the methodology on which ours is based,
please cite the relevant work. This may include:

- [`chronofix`](https://github.com/epic-ic/chronofix) by Knock and Nash,
  whose model `chronodist` follows.
- [Estimating epidemiological delay distributions for infectious
  diseases](https://doi.org/10.1101/2024.01.12.24301247) by Park *et
  al.* (2024).
- [Best practices for estimating and reporting epidemiological delay
  distributions of infectious
  diseases](https://doi.org/10.1371/journal.pcbi.1012520) by Charniga
  *et al.* (2024).
- The [`primarycensored`](https://primarycensored.epinowcast.org/) and
  [`epidist`](https://epidist.epinowcast.org/) packages, using
  `citation("primarycensored")` and `citation("epidist")`.

## Contributors

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->

<!-- prettier-ignore-start -->

<!-- markdownlint-disable -->

All contributions to this project are gratefully acknowledged using the
[`allcontributors` package](https://github.com/ropensci/allcontributors)
following the [allcontributors](https://allcontributors.org)
specification. Contributions of any kind are welcome!

<a href="https://github.com/seabbs/chronodist/commits?author=seabbs">seabbs</a>

<!-- markdownlint-enable -->

<!-- prettier-ignore-end -->

<!-- ALL-CONTRIBUTORS-LIST:END -->
