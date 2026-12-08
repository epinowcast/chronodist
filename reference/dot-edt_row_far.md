# Rows far from their observation time

A row's reach is the latest an event can fall after its root (see
[`.edt_reach()`](https://epidisttree.epinowcast.org/reference/dot-edt_reach.md)).
A row is far when its latest recorded date is at least its reach before
its observation time, or that time is infinite. Every event below a root
up to the reach before the observation time has happened by then. A
later root makes every recorded date wrong. So a far row's likelihood is
a sum over earlier roots without censoring, plus a term that depends
only on which events are recorded. The Stan likelihood builds that term
once per stratum, pathway and recorded pattern.

## Usage

``` r
.edt_row_far(dates, g, tobs, st, D, shift = 0L)
```

## Arguments

- dates:

  Integer matrix of recorded dates, one row per row of data and one
  column per event, `.edt_missing_date` or `NA` where unrecorded.

- g:

  Pathway of each row.

- tobs:

  Observation time of each row.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay.

- shift:

  Largest shift of an error kernel, `0` without one.

## Value

An integer vector, `0` for a row near its observation time and otherwise
the index of its pathway and recorded pattern, from `1` to the number of
pathways times `2^E`.
