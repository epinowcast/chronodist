# A family as a `brms` family

Used by
[`chronodist_family()`](https://chronodist.epinowcast.org/reference/chronodist_family.md),
which must attach `delay_families` and `error` to the family. A name or
a function cannot hold them, so this calls a family function, and builds
a family name or a `stats` family with
[`brms::brmsfamily()`](https://paulbuerkner.com/brms/reference/brmsfamily.html).
The name `"gengamma"` gives
[`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html).
A `brms` or custom family is returned unchanged.

## Usage

``` r
.cd_brmsfamily(family)
```

## Arguments

- family:

  A family object, family function or name.

## Value

A `brmsfamily`, or `family` unchanged when it is a custom family.
