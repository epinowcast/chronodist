# Closed-form indices of each row

Everything the closed-form likelihood needs from a row that does not
depend on parameters, built once in R rather than in every gradient. As
in epidist's marginal model, Stan then only looks these up.

## Usage

``` r
.cd_row_index(
  dates,
  g,
  tobs,
  st,
  D,
  n_k,
  pairs = .cd_pairs(st),
  far = .cd_row_far(dates, g, tobs, st, D, kw),
  split = TRUE,
  stratum = rep(1L, nrow(dates)),
  curve = FALSE,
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

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay.

- n_k:

  Number of delays.

- pairs:

  Output of
  [`.cd_pairs()`](https://samabbott.co.uk/chronodist/reference/dot-cd_pairs.md).

- far:

  Output of
  [`.cd_row_far()`](https://samabbott.co.uk/chronodist/reference/dot-cd_row_far.md).
  Rows far from their observation time are indexed as if it were
  infinite.

- split:

  Whether rows near their observation time sum their roots up to their
  latest recorded date and look the later roots up. `FALSE` sums every
  root of a near row, which the tests use as the reference. The lookup
  assumes each row's root window ends at its observation time, as
  [`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)
  builds it.

- stratum:

  Stratum of each row, as in
  [`.cd_row_patterns()`](https://samabbott.co.uk/chronodist/reference/dot-cd_row_patterns.md).

- curve:

  Whether the root prior is a curve, as in
  [`.cd_row_patterns()`](https://samabbott.co.uk/chronodist/reference/dot-cd_row_patterns.md).

- kw:

  Largest shift of an error kernel (see
  [`.cd_error_reach_of()`](https://samabbott.co.uk/chronodist/reference/dot-cd_error_reach_of.md)).
  A row is far only when its latest record is also more than this before
  its observation time. With a kernel no row shares its messages, as
  they depend on where the row's window falls.

## Value

A list of integer arrays, each with one row per row of data:

- `cfcol`, by event: the column of the event's evidence coefficients in
  Stan, `kind * E + e` for event `e` of `E` with a record of kind `0`
  (unrecorded), `1` (recorded by the observation time) or `2` (recorded
  after it), so above `E` means recorded;

- `root`: the earliest and the latest recorded date;

- `basis` and `offset`, by child of the root (up to two) and term
  (five): the basis function (`-1` for no term, `0` for a constant) and
  offset of each term of the child's message to the root. Basis
  functions are numbered as in
  [`.cd_tables()`](https://samabbott.co.uk/chronodist/reference/dot-cd_tables.md);

- `far`: as `far`;

- `late`: the pathway and recorded pattern of each row with a finite
  observation time, and `0` for every other row. A root after a row's
  latest recorded date, or after its reach (see
  [`.cd_row_far()`](https://samabbott.co.uk/chronodist/reference/dot-cd_row_far.md))
  before its observation time if far, makes every record wrong. So the
  likelihood of those roots depends only on the pathway, the pattern and
  how far the observation time is from the cut. The Stan likelihood
  builds it once per stratum, pathway and pattern and looks each row's
  value up. A row without an observation time sums every root, as none
  is cut.

- `mpat`: the output of
  [`.cd_row_patterns()`](https://samabbott.co.uk/chronodist/reference/dot-cd_row_patterns.md).
