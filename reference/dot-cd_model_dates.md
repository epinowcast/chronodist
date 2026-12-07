# The recorded dates of a model as a matrix

The `cd_d` columns of an `epidist_chronodist_model`, relative to each
row's anchor. A subset of the columns is not a valid model, and
`epidist`'s methods for `epidist_data` warn and drop the class, so the
columns are taken from a plain data frame.

## Usage

``` r
.cd_model_dates(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

## Value

An integer matrix with one row per row of `data` and one column per
event, `.cd_missing_date` where unrecorded.
