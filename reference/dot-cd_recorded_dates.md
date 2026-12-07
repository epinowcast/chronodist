# Recorded dates of each row of the model data

Recorded dates of each row of the model data

## Usage

``` r
.cd_recorded_dates(data, events)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

- events:

  Event names, in the order of the `cd_d` columns.

## Value

A numeric matrix of dates (days since 1970-01-01), rows by events, `NA`
where unrecorded.
