# Recorded dates of each row of the model data

Recorded dates of each row of the model data

## Usage

``` r
.edt_recorded_dates(data, events)
```

## Arguments

- data:

  An `epidist_tree_model`.

- events:

  Event names, in the order of the `edt_d` columns.

## Value

A numeric matrix of dates (days since 1970-01-01), rows by events, `NA`
where unrecorded.
