# Whether each row may still be waiting for an event

A row may be waiting for an unrecorded event only if every pathway it
may take reaches the event and no event after it is recorded.

## Usage

``` r
.edt_may_wait(date_mat, g, paths, st, e)
```

## Arguments

- date_mat:

  Recorded dates of the rows, one column per event.

- g, paths:

  First possible pathway and bit mask of the possible pathways of each
  row.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- e:

  The event.

## Value

A logical vector, one per row.
