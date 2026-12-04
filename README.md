
# chronodist <a href="https://seabbs.github.io/chronodist/"><img src="man/figures/logo.png" align="right" height="139" alt="chronodist website" /></a>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/seabbs/chronodist/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/seabbs/chronodist/actions/workflows/R-CMD-check.yaml)
[![MIT
license](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/seabbs/chronodist/blob/HEAD/LICENSE)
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

## Quickstart

We recommend reading the vignettes in this order.

- To get started, [simulate a line list, fit the model and correct the
  dates](https://seabbs.github.io/chronodist/articles/chronodist.html).
- For the likelihood and how it compares with `chronofix`, the [model
  guide](https://seabbs.github.io/chronodist/articles/model.html).

## Installation

<details>

<summary>

Installing the package
</summary>

Install the development version from GitHub.

``` r
# install.packages("remotes")
remotes::install_github("seabbs/chronodist", dependencies = TRUE)
```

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

</details>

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

## Citation

If you use `chronodist` in your work, please consider citing it using
`citation("chronodist")`.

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
