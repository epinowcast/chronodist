# Model columns of a line list

Dates become days since each row's earliest recorded date (its anchor),
with `.cd_missing_date` where unrecorded.

## Usage

``` r
.cd_model_columns(data, date_mat, g, win, primary, smooth)
```

## Arguments

- data:

  The line list, rows with no recorded date dropped.

- date_mat:

  Matrix of recorded dates from
  [`.cd_date_matrix()`](https://samabbott.co.uk/chronodist/reference/dot-cd_date_matrix.md).

- g:

  Pathway index of each row.

- win:

  The root window from
  [`.cd_root_window()`](https://samabbott.co.uk/chronodist/reference/dot-cd_root_window.md).

- primary:

  The resolved `primary`.

- smooth:

  Whether the root prior is a smooth curve.

## Value

A data frame with the columns of `data` that are not event dates, and
the model's columns.
