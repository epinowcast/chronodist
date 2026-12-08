# The closed form's basis and offsets as one array

The closed form's basis and offsets as one array

## Usage

``` r
.edt_pack_basis(basis, offset)
```

## Arguments

- basis, offset:

  Arrays with a row for each component of a possible pathway, from
  [`.edt_data_index()`](https://epidisttree.epinowcast.org/reference/dot-edt_data_index.md).

## Value

An array with `basis` in rows 1 and 2 of its second dimension and
`offset` in rows 3 and 4.
