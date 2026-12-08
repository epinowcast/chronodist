# A fixed root curve from an incidence curve

A fixed root curve from an incidence curve

## Usage

``` r
.edt_fixed_curve(curve, date_min, obs_date)
```

## Arguments

- curve:

  A data frame with columns `date` and `incidence`, such as the median
  incidence by date from `epinowcast` or `EpiNow2`.

- date_min, obs_date:

  First and last day of the root window, as integers.

## Value

The log of the curve over the window, normalised over it.
