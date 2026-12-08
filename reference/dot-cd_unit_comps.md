# The components of an individual in a fit

Read from the Stan data, `cd_cmp`, `cd_crow` and `cd_unit` (see
[`.cd_components()`](https://chronodist.epinowcast.org/reference/dot-cd_components.md)).

## Usage

``` r
.cd_unit_comps(prep, i, g)
```

## Arguments

- prep:

  A `brmsprep` object.

- i:

  The row of the fitted data the individual is counted on.

- g:

  The row's pathway, used when the data have no components.

## Value

A data frame with each component's `pathway`, whether it is `possible`,
and the `row` whose parameters it takes.
