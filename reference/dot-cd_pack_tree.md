# A pathway structure's per-event matrices as one array

A pathway structure's per-event matrices as one array

## Usage

``` r
.cd_pack_tree(st)
```

## Arguments

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://chronodist.epinowcast.org/reference/dot-cd_delay_structure.md).

## Value

A pathways by 4 by events array holding `active`, `parent`, `pdelay` and
`order` in turn.
