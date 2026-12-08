# A pathway structure's per-event matrices as one array

A pathway structure's per-event matrices as one array

## Usage

``` r
.edt_pack_tree(st)
```

## Arguments

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

## Value

A pathways by 4 by events array holding `active`, `parent`, `pdelay` and
`order` in turn.
