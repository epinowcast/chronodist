# Columns the `chronodist` model passes to Stan

Their order is the order of the `vint` variables in the model.

## Usage

``` r
.cd_vint_cols(st)
```

## Arguments

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

## Value

Character vector of column names.
