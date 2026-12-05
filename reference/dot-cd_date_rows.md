# Sample the true dates of every row and apply a function to each

[`chronodist_dates()`](https://samabbott.co.uk/chronodist/reference/chronodist_dates.md)
summarises each row as it goes rather than building the long draws of
[`chronodist_date_draws()`](https://samabbott.co.uk/chronodist/reference/chronodist_date_draws.md),
which keeps it fast and small for large line lists.

## Usage

``` r
.cd_date_rows(prep, data, fun)
```

## Arguments

- prep:

  A `brmsprep` object for the rows of `data`.

- data:

  An `epidist_chronodist_model`.

- fun:

  A function of one row's samples, a list with `row`, `id`, `pathway`,
  `events`, `recorded` (dates), `tobs` (the row's observation time as
  days since 1970-01-01), `true` (a draws by events matrix of true dates
  as days since 1970-01-01) and `error` (a draws by events logical
  matrix, `NA` for unrecorded events). It returns a data frame.

## Value

The row-bound output of `fun`.
