# Closed-form indices of each row

Everything the closed-form likelihood needs from a row that does not
depend on parameters, built once in R rather than in every gradient. As
in epidist's marginal model, Stan then only looks these up.

## Usage

``` r
.cd_row_index(dates, g, tobs, st, D, real_time, n_k, pairs = .cd_pairs(st))
```

## Arguments

- dates:

  Integer matrix of recorded dates, one row per row of data and one
  column per event, `-100000` or `NA` where unrecorded.

- g:

  Pathway of each row.

- tobs:

  Observation time of each row.

- st:

  The tree structure from
  [`.delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-delay_structure.md).

- D:

  Maximum delay.

- real_time:

  Whether the observation time truncates.

- n_k:

  Number of delays.

- pairs:

  Output of
  [`.cd_pairs()`](https://samabbott.co.uk/chronodist/reference/dot-cd_pairs.md).

## Value

A list of integer arrays, each with one row per row of data:

- `cfcol`, by event: the column of the event's evidence coefficients in
  Stan, `kind * E + e` for event `e` of `E` with a record of kind `0`
  (unrecorded), `1` (recorded by the observation time) or `2` (recorded
  after it), so above `E` means recorded;

- `root`: `depth * D` days before the earliest recorded date, and the
  latest recorded date;

- `basis` and `offset`, by child of the root (up to two) and term
  (five): the basis function (`-1` for no term, `0` for a constant) and
  offset of each term of the child's message to the root. Basis
  functions are numbered as in
  [`.cd_tables()`](https://samabbott.co.uk/chronodist/reference/dot-cd_tables.md).
