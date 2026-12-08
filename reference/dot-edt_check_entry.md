# Check the entry event of a line list

Check the entry event of a line list

## Usage

``` r
.edt_check_entry(entry, st)
```

## Arguments

- entry:

  `NULL` or an event name.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

## Value

`NULL` when the line list is defined by the root event of every pathway,
otherwise `entry`.
