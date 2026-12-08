# Possible pathways of each individual in a line list

Reads each individual's possible pathways from the `pathway` column. A
character value is one pathway and `NA` is any pathway. A list-column
gives a set of pathways, where `NA` or an empty element is any pathway.
A recorded date for an event a pathway does not have removes that
pathway. Checks that every pathway is in `delays` and that everyone has
a possible pathway left.

## Usage

``` r
.edt_resolve_pathway(data, pathway, st, date_mat)
```

## Arguments

- data:

  The line list.

- pathway:

  `NULL` for a single pathway, or the name of the column of `data`
  giving each individual's pathway or possible pathways.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- date_mat:

  Matrix of recorded dates from
  [`.edt_date_matrix()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_matrix.md).

## Value

A list with `g`, the index in `st$pathways` of each individual's first
possible pathway, and `paths`, a bitmask of their possible pathways,
with bit `k - 1` for pathway `k`.
