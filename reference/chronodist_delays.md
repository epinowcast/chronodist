# Specify the delays between events in a line list

Describes which events follow which. Each row is a delay from the event
`from` to the event `to`, with its own distribution family and
parameters. Within a pathway the delays must form a tree with a single
root event (for example onset), so that every other event has exactly
one preceding event.

## Usage

``` r
chronodist_delays(
  from,
  to,
  pathway = NULL,
  family = brms::lognormal(),
  name = NULL
)
```

## Arguments

- from, to:

  Character vectors of event names. They must match columns of the line
  list.

- pathway:

  Optional list (or vector) giving, for each delay, the pathways it
  applies to. `NULL` means a single pathway with every delay.

- family:

  A delay family, or a list with one per delay. Any family
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  supports and `primarycensored` implements:
  [`brms::lognormal()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  (the default), `Gamma(link = "log")`,
  [`brms::weibull()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
  [`brms::exponential()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  or
  [`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html).
  Character names (`"lognormal"`, `"gamma"`, ...) are also accepted.

- name:

  Optional names used to suffix each delay's distributional parameters.
  Lower case letters only. The first delay's name is ignored. Defaults
  to the letters of `paste0(from, to)`.

## Value

A data frame of class `chronodist_delays`.

## Details

Pathways only say which events can happen to an individual. Individuals
who are never hospitalised, for example, have no hospitalisation event
and their outcome follows onset directly. A delay that applies to
several pathways has one set of parameters. Differences between
pathways, or any other covariate, go in the `brms` formula of the
delay's parameters, for example `muhd ~ pathway`. This replaces the
separate per-group delays of `chronofix`.

Each delay gets its own distributional parameters, named after the
delay. The first delay uses the plain names (`mu`, `sigma` for a
lognormal), so it is the delay
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
treats as the main one. Later delays append their `name`, so a lognormal
delay named `hd` has `muhd` and `sigmahd`.

## See also

Other delays:
[`as_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/as_chronodist_delays.md)

## Examples

``` r
chronodist_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  family = list(brms::lognormal(), brms::lognormal(), brms::weibull())
)
#>    from     to      dist      name pathway
#> 1 onset report lognormal               all
#> 2 onset   hosp lognormal onsethosp     all
#> 3  hosp  death   weibull hospdeath     all
#>                                                                                                                                                                                                                                   family
#> 1          lognormal, identity, function (mu) , link(mu, link = slink), function (eta) , inv_link(eta, link = slink), mu, sigma, real, 0, Inf, FALSE, NA, weights, subset, cens, trunc, mi, index, logscale, log, log, 0, , mu, sigma, 1
#> 2          lognormal, identity, function (mu) , link(mu, link = slink), function (eta) , inv_link(eta, link = slink), mu, sigma, real, 0, Inf, FALSE, NA, weights, subset, cens, trunc, mi, index, logscale, log, log, 0, , mu, sigma, 1
#> 3 weibull, log, function (mu) , link(mu, link = slink), function (eta) , inv_link(eta, link = slink), mu, shape, real, 0, Inf, FALSE, NA, weights, subset, cens, trunc, mi, index, log, log, 0, , shape, mu ./ tgamma(1 + 1 ./ shape), 3
```
