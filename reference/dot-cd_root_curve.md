# The log root curve of a `brmsprep`

The curve is the `lroot` distributional parameter on the rows that hold
the days of the root window, which have a weight of zero (see
[`.cd_window_rows()`](https://samabbott.co.uk/chronodist/reference/dot-cd_window_rows.md)).
It is normalised over the window for each draw.

## Usage

``` r
.cd_root_curve(prep, cache = new.env())
```

## Arguments

- prep:

  A `brmsprep` object.

- cache:

  An environment that keeps the curve of the last `prep`, as it is the
  same for every row.

## Value

A draw by day matrix of the log root prior over the root window.
