# Warn that a later entry event can cut the default maximum delays short

A line list defined by an entry event after the root holds only those
whose entry event has happened by the observation time. The delays up to
the entry event are then cut short without any row waiting for them, so
the default `max_delay` cannot allow for it.

## Usage

``` r
.edt_check_entry_default(entry, st, row_obs)
```

## Arguments

- entry:

  The entry event, or `NULL`.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- row_obs:

  Observation time of each row.

## Value

`NULL`, invisibly, with a warning when the entry event ends a delay and
an observation time is finite.
