# Rows that share their messages below the root

The messages to the root depend only on a row's stratum and pathway, on
its dates below the root relative to the earliest of them, and on its
observation time relative to that date where it is near enough to
truncate them. They do not depend on the root's own date or on where the
row's root window falls. Rows of a closed-form pathway that share these
form a *pattern*, and the Stan likelihood builds each pattern's messages
once per stratum (`chronodist_closed_msgs()`). Each row then sums them
over its own root window. A row far from its observation time ignores
it.

## Usage

``` r
.cd_row_patterns(
  dates,
  g,
  tobs,
  far,
  st,
  D,
  pairs = .cd_pairs(st),
  stratum = rep(1L, nrow(dates)),
  curve = FALSE,
  late = rep(0L, nrow(dates)),
  kw = 0L
)
```

## Arguments

- dates:

  Integer matrix of recorded dates, one row per row of data and one
  column per event, `.cd_missing_date` or `NA` where unrecorded.

- g:

  Pathway of each row.

- tobs:

  Observation time of each row.

- far:

  Output of
  [`.cd_row_far()`](https://samabbott.co.uk/chronodist/reference/dot-cd_row_far.md).

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay.

- pairs:

  Output of
  [`.cd_pairs()`](https://samabbott.co.uk/chronodist/reference/dot-cd_pairs.md).

- stratum:

  Stratum of each row. Rows of different strata are never in one
  pattern.

- curve:

  Whether the root prior is a curve, which stores less per pattern.

- late:

  The `late` index of
  [`.cd_row_index()`](https://samabbott.co.uk/chronodist/reference/dot-cd_row_index.md).

- kw:

  Largest shift of an error kernel (see
  [`.cd_error_reach_of()`](https://samabbott.co.uk/chronodist/reference/dot-cd_error_reach_of.md)).
  A row is far only when its latest record is also more than this before
  its observation time. With a kernel no row shares its messages, as
  they depend on where the row's window falls.

## Value

An integer matrix with one row per row of data and three columns: the
pattern of the row, then the first position before and the last position
of its messages in the Stan store. Positions do not overlap between
patterns, and those of a stratum's patterns are contiguous when rows are
sorted by stratum.

## Details

The grid of other pathways also holds the root's evidence, so a grid
row's pattern takes every date (`chronodist_grid_msgs()`). Its messages
stop changing once its observation time is past its grid and every delay
from it.
