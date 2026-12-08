# The anchor date of each row

Recorded dates are stored relative to the row's anchor, its earliest
recorded date. The fitted data are aggregated without the anchor, so it
is recovered from the first day of the row's root window, which is
`date_min`.

## Usage

``` r
.edt_row_anchor(data)
```

## Arguments

- data:

  An `epidist_tree_model`, or the data of a fit with its attributes.

## Value

A `Date` vector.
