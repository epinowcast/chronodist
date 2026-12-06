# Pathway and recorded pattern of each row

Pathway and recorded pattern of each row

## Usage

``` r
.cd_row_pattern(dates, g, st)
```

## Arguments

- dates:

  Integer matrix of recorded dates, one row per row of data and one
  column per event, `.cd_missing_date` or `NA` where unrecorded.

- g:

  Pathway of each row.

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

## Value

An integer vector indexing each row's pathway and which of its events
are recorded, from `1` to the number of pathways times `2^E`.
