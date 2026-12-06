# Imputed line lists from a `brmsprep`

Imputed line lists from a `brmsprep`

## Usage

``` r
.cd_imputations(prep, data, index)
```

## Arguments

- prep:

  A `brmsprep` object.

- data:

  The `epidist_chronodist_model` behind it.

- index:

  The `index` of
  [`.cd_prepare()`](https://samabbott.co.uk/chronodist/reference/dot-cd_prepare.md)
  for the draws in `prep`.

## Value

A data frame as returned by
[`chronodist_linelist()`](https://samabbott.co.uk/chronodist/reference/chronodist_linelist.md).
