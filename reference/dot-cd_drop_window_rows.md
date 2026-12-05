# Drop the rows that hold the days of the root window

A fit with a smooth root curve has one row per day of the root window,
with no individuals (see
[`.cd_window_rows()`](https://samabbott.co.uk/chronodist/reference/dot-cd_window_rows.md)).
They are dropped when such data, for example `fit$data`, are passed to
the date functions.

## Usage

``` r
.cd_drop_window_rows(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

## Value

`data` without rows whose weight `n` is zero.
