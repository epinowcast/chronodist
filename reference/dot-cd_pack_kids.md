# Pack each pathway's children of the root with the events below them

Pack each pathway's children of the root with the events below them

## Usage

``` r
.cd_pack_kids(kids)
```

## Arguments

- kids:

  The output of
  [`.cd_kids()`](https://chronodist.epinowcast.org/reference/dot-cd_kids.md).

## Value

An integer pathway by 2 by event array: `[g, 1, ]` is `kids[g, ]` and
`[g, 2, ]` is `below[g, ]`.
