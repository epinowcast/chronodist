# Children of the root of each pathway

Children of the root of each pathway

## Usage

``` r
.cd_kids(st)
```

## Arguments

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

## Value

A list of pathway by event matrices: `kids`, the children of the root in
topological order padded with `0`, and `below`, the event below each
child of the root (`0` for none).
