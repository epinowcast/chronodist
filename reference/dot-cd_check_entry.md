# Check the entry event of a line list

Check the entry event of a line list

## Usage

``` r
.cd_check_entry(entry, st, real_time)
```

## Arguments

- entry:

  `NULL` or an event name.

- st:

  The tree structure from
  [`.delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-delay_structure.md).

- real_time:

  Whether the fit is in real time.

## Value

`NULL` when the line list is defined by the root event of every pathway,
otherwise `entry`.
