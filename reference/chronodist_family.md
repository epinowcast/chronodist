# Give some delays their own distribution family

The `family` of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
is shared by every delay. `chronodist_family()` gives some delays a
different family, by the delay names of
[`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md).
It returns `family` as a normal `brms` family that
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
accepts. The families of the named delays are kept in its
`delay_families` element.

## Usage

``` r
chronodist_family(family = brms::lognormal(), ...)
```

## Arguments

- family:

  The family of the first delay, and of every delay not named in `...`.

- ...:

  Families of other delays, named by delay. The first delay cannot be
  named here, as it takes `family`.

## Value

A `brmsfamily` with a `delay_families` element.

## Details

Any family that
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
supports and `primarycensored` implements can be used:
[`brms::lognormal()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
`Gamma(link = "log")`,
[`brms::weibull()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
[`brms::exponential()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
or
[`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html).
Character names (`"lognormal"`, `"gamma"`, ...) are also accepted.

## See also

Other delays:
[`as_chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/as_chronodist_delays.md),
[`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md)

## Examples

``` r
delays <- chronodist_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death")
)
# Gamma delays, except a Weibull delay from hospitalisation to death.
chronodist_family(Gamma(link = "log"), hospdeath = brms::weibull())
#> 
#> Family: gamma 
#> Link function: log 
#> 

# The distributions of a chronofix delay map, one per delay.
delay_map <- data.frame(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  distribution = c("gamma", "log-normal", "gamma")
)
delays <- as_chronodist_delays(delay_map)
dist <- sub("log-normal", "lognormal", delay_map$distribution)
do.call(
  chronodist_family,
  c(list(dist[1]), stats::setNames(as.list(dist[-1]), delays$name[-1]))
)
#> 
#> Family: gamma 
#> Link function: log 
#> 
```
