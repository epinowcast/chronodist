# Cap on the observation time of a row

Past this every true date the likelihood sums over is before the
observation time, so truncation has no effect. Capping it lets rows with
the same pattern be aggregated, and keeps their sum over the root's date
in constant runs.

## Usage

``` r
.cd_tobs_cap(max_rel, depth, D)
```

## Arguments

- max_rel:

  Latest recorded date relative to the anchor.

- depth:

  Depth of the pathway.

- D:

  Maximum delay.

## Value

The cap, relative to the anchor.
