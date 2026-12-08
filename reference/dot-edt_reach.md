# Reach of each pathway

The latest an event can fall after the root: the longest sum along a
path of the maximum delays less one day.

## Usage

``` r
.edt_reach(st, D)
```

## Arguments

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- D:

  One maximum delay for every delay, or one per delay.

## Value

An integer vector with one reach per pathway.
