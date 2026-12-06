# Pairs of delays in sequence used by the closed-form likelihood

An event below the root with a leaf below it needs the pmf of its own
delay followed by the leaf's. Each distinct pair is built once per
stratum in Stan.

## Usage

``` r
.cd_pairs(st)
```

## Arguments

- st:

  The tree structure from
  [`.cd_delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_structure.md).

## Value

A list with `pairs`, a matrix of delay index pairs with at least one
row, `index`, a pathway by event matrix of each event's pair (`0` for
none), and `closed`, whether each pathway uses the closed form.
