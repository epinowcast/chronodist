# The draw and row columns of long draws for several rows

Draws vary fastest, then rows, as in `tidybayes`.

## Usage

``` r
.edt_long_rows(index, rows, strata = NULL)
```

## Arguments

- index:

  The `index` of
  [`.edt_prepare()`](https://epidisttree.epinowcast.org/reference/dot-edt_prepare.md).

- rows:

  Rows of `newdata`.

- strata:

  `NULL` or the strata columns of `newdata`, put first.

## Value

A data frame with the strata columns, `.row` and the columns of `index`,
one row per draw and row.
