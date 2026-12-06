# Reach of each pathway

The latest an event can fall after the root: the longest sum along a
path of the maximum delays less one day.

## Usage

``` r
.cd_reach(st, D)
```

## Arguments

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

- D:

  One maximum delay for every delay, or one per delay.

## Value

An integer vector with one reach per pathway.
