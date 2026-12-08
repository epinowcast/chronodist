# Model columns of a line list

Dates become days since each row's earliest recorded date (its anchor),
with `.edt_missing_date` where unrecorded.

## Usage

``` r
.edt_model_columns(data, date_mat, g, win, smooth)
```

## Arguments

- data:

  The line list, rows with no recorded date dropped.

- date_mat:

  Matrix of recorded dates from
  [`.edt_date_matrix()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_matrix.md).

- g:

  Pathway index of each row.

- win:

  The root window from
  [`.edt_root_window()`](https://epidisttree.epinowcast.org/reference/dot-edt_root_window.md).

- smooth:

  Whether the root prior is a smooth curve.

## Value

A data frame with the columns of `data` that are not event dates, and
the model's columns.
