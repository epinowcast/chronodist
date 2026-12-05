# Delay draws of one delay as `epidist` delay draws

Uses
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html),
which records the family. An exponential delay becomes a gamma with
shape one, which `epidist` has a closed form for.

## Usage

``` r
.cd_as_delay_draws(d)
```

## Arguments

- d:

  Draws of one delay.

## Value

An `epidist_delay_draws` object.
