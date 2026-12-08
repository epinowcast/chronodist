# Recorded dates of a line list as an integer matrix

Recorded dates of a line list as an integer matrix

## Usage

``` r
.edt_date_matrix(data, events)
```

## Arguments

- data:

  The line list.

- events:

  Event names, which are columns of `data`.

## Value

An integer matrix with one row per individual and one column per event,
`NA` where unrecorded.
