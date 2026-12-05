# Resolve a delay family through `epidist`

Uses
[`epidist::epidist_family()`](https://epidist.epinowcast.org/reference/epidist_family.html)
to give the family its `epidist` distributional parameters, links and
Stan parameterisation.

## Usage

``` r
.cd_family(family)
```

## Arguments

- family:

  A family object, family function or name.

## Value

An `epidist` family.

## Details

A family name or a `stats` family is first built with
[`brms::brmsfamily()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
as `epidist` does not yet give the other parameters of such a family
their default links (epinowcast/epidist#831).
