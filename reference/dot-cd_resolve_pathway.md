# Pathway of each individual in a line list

Checks that every pathway is in `delays` and that nobody has a date for
an event outside their pathway.

## Usage

``` r
.cd_resolve_pathway(data, pathway, st, date_mat)
```

## Arguments

- data:

  The line list.

- pathway:

  `NULL` for a single pathway, or the name of the column of `data`
  giving each individual's pathway.

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

- date_mat:

  Matrix of recorded dates from
  [`.cd_date_matrix()`](https://samabbott.co.uk/chronodist/reference/dot-cd_date_matrix.md).

## Value

The index of each individual's pathway in `st$pathways`.
