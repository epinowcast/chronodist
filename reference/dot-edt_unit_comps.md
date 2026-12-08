# The components of an individual in a fit

Read from the Stan data, `edt_cmp`, `edt_crow` and `edt_unit` (see
[`.edt_components()`](https://epidisttree.epinowcast.org/reference/dot-edt_components.md)).

## Usage

``` r
.edt_unit_comps(prep, i, g)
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
