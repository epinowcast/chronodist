# Pathway of each draw of a row

Samples each draw's pathway from its posterior given the row's dates,
with weights proportional to the pathway's probability times its
unnormalised likelihood.

## Usage

``` r
.cd_pick_pathway(set, ups, lpp)
```

## Arguments

- set:

  The row's possible pathways.

- ups:

  The output of
  [`.cd_upward()`](https://chronodist.epinowcast.org/reference/dot-cd_upward.md)
  for each pathway in `set`.

- lpp:

  A draw by pathway matrix of log pathway probabilities, or `NULL` with
  one pathway.

## Value

The position in `set` of each draw's pathway.
