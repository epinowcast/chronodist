# Whether the closed-form likelihood applies to a pathway

The closed form covers trees of depth one or two in which every event
below the root has at most one child, such as onset to report and onset
to hospitalisation to outcome. Other trees use the grid.

## Usage

``` r
.edt_closed_ok(g, st)
```

## Arguments

- g:

  Pathway index.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

## Value

`TRUE` or `FALSE`.
