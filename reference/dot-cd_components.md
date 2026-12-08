# The pathways of each individual as components

A component is one pathway of an individual, with the row whose
parameters it takes. Without the pathway probabilities in the model an
individual is one component, its own pathway on its own row. With them,
an individual has a component for every pathway, as each pathway's
probability of being in the line list normalises it. The components of
its possible pathways also give its likelihood. They take the row of
their pathway when the individual has one (see
[`.cd_pathway_rows()`](https://chronodist.epinowcast.org/reference/dot-cd_pathway_rows.md)),
and its own row otherwise.

## Usage

``` r
.cd_components(data)
```

## Arguments

- data:

  An `epidist_chronodist_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

## Value

A list with `data`, the components of possible pathways as rows of
`data` with `cd_pathway` set to their pathway; `crow`, a matrix with
each component's pathway, whether it is possible, and its row in `data`
or `0`; `cmp`, a matrix with each row's first component and number of
components, and for the row an individual is counted on, the first
position of its components in `unit` and their number; and `unit`, the
components of each individual in turn.

## Details

Components are sorted by their row, so the stratum loop of the
likelihood finds each row's components together, and listed again by
individual. The index arrays of the closed forms are built on the
components of possible pathways, so each holds an individual's dates
under one pathway.
