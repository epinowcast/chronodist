# Imputed line lists from a `brmsprep`

Imputed line lists from a `brmsprep`

## Usage

``` r
.edt_imputations(prep, data, index)
```

## Arguments

- prep:

  A `brmsprep` object.

- data:

  The `epidist_tree_model` behind it.

- index:

  The `index` of
  [`.edt_prepare()`](https://epidisttree.epinowcast.org/reference/dot-edt_prepare.md)
  for the draws in `prep`.

## Value

A data frame as returned by
[`epidisttree_linelist()`](https://epidisttree.epinowcast.org/reference/epidisttree_linelist.md).
