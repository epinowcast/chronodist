# Delay draws of one delay as `epidist` delay draws

Uses
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html),
which records the family.

## Usage

``` r
.edt_as_delay_draws(d, by = NULL)
```

## Arguments

- d:

  Draws of one delay.

- by:

  Columns to keep for colouring, or `NULL`.

## Value

An `epidist_delay_draws` object.
