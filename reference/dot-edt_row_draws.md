# Long draws of one row's true dates

Long draws of one row's true dates

## Usage

``` r
.edt_row_draws(s, index)
```

## Arguments

- s:

  One row's samples, as passed to `fun` by
  [`.edt_date_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_rows.md).

- index:

  The `index` of
  [`.edt_prepare()`](https://epidisttree.epinowcast.org/reference/dot-edt_prepare.md)
  for the draws.

## Value

A data frame as returned by
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md).
