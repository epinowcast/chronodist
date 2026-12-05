# Delays on the path from the root to the entry event

Delays on the path from the root to the entry event

## Usage

``` r
.cd_entry_path(g, entry, st)
```

## Arguments

- g:

  Group index.

- entry:

  Index of the event that puts an individual in the line list, or `0`
  for the root. An unrecorded entry event must have happened by `tobs`.
  In real time the likelihood is divided by the probability that it has
  and that at least one date is recorded (see
  [`.cd_cond_lnorm()`](https://samabbott.co.uk/chronodist/reference/dot-cd_cond_lnorm.md)).

- st:

  The tree structure from
  [`.delay_structure()`](https://samabbott.co.uk/chronodist/reference/dot-delay_structure.md).

## Value

Delay indices, from the entry event up to the root.
