# Whether the closed-form likelihood applies to a pathway

The closed form covers trees of depth one or two in which every event
below the root has at most one child, such as onset to report and onset
to hospitalisation to outcome. Other trees use the grid.

## Usage

``` r
.cd_closed_ok(g, st)
```

## Arguments

- g:

  Pathway index.

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

## Value

`TRUE` or `FALSE`.
