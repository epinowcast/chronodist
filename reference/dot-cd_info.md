# The settings of a `chronodist` model

The settings are the attributes named in
[`.cd_attrs()`](https://samabbott.co.uk/chronodist/reference/dot-cd_attrs.md).
Data keep them as attributes. The family keeps them in `chronodist`, as
do a fit and a `brmsprep` through their family.

## Usage

``` r
.cd_info(x, fit = NULL)
```

## Arguments

- x:

  An `epidist_chronodist_model`, or anything
  [`.cd_family_info()`](https://samabbott.co.uk/chronodist/reference/dot-cd_family_info.md)
  takes.

- fit:

  `NULL`, or anything
  [`.cd_family_info()`](https://samabbott.co.uk/chronodist/reference/dot-cd_family_info.md)
  takes. Its delays, which carry the fitted families, replace those of
  `x`.

## Value

A named list.
