# A family as a `brms` family

Calls a family function, and builds a family name or a `stats` family
with
[`brms::brmsfamily()`](https://paulbuerkner.com/brms/reference/brmsfamily.html).
A `brms` family without the links of its other parameters, as
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
gives for a `stats` family, is rebuilt the same way so they get their
default links (epinowcast/epidist#831).

## Usage

``` r
.cd_brmsfamily(family)
```

## Arguments

- family:

  A family object, family function or name.

## Value

A `brmsfamily`, or `family` unchanged when it is a custom family or the
name `"gengamma"`.
