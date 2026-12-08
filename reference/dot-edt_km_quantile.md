# Quantile of a delay from recorded and pending rows

The Kaplan-Meier estimate of the distribution of a delay, with each
recorded delay an event and each row still waiting for its later date
censored at the days it has been followed.

## Usage

``` r
.edt_km_quantile(x, waiting, p)
```

## Arguments

- x:

  Recorded delays in days.

- waiting:

  Days followed by each row still waiting.

- p:

  The probability.

## Value

The smallest recorded delay at which the estimated distribution reaches
`p`, or `NULL` if it does not.
