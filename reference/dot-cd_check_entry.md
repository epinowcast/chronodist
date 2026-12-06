# Check the entry event of a line list

Check the entry event of a line list

## Usage

``` r
.cd_check_entry(entry, st)
```

## Arguments

- entry:

  `NULL` or an event name.

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

## Value

`NULL` when the line list is defined by the root event of every pathway,
otherwise `entry`.
