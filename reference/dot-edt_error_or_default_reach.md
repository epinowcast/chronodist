# The reach of a fit's error kernel

The reach of a fit's error kernel

## Usage

``` r
.edt_error_or_default_reach(reach, info)
```

## Arguments

- reach:

  The `edt_error_reach` of the fit's Stan data, or `NULL`.

- info:

  The model settings, as from
  [`.edt_family_info()`](https://epidisttree.epinowcast.org/reference/dot-edt_family_info.md).

## Value

`reach`, or the reach in `info` without it.
