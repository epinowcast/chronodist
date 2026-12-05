# Posterior median and 95% interval of each event's true date

The median and interval are quantiles of type 1, so each is a date. For
an unrecorded event in a real-time fit the summary is over the draws in
which the event has happened by the observation time, as that is the
date a missing event would be imputed with.

## Usage

``` r
.cd_true_summary(true_ev, unrecorded, tobs, real_time)
```

## Arguments

- true_ev:

  Matrix of true date draws, draws by events.

- unrecorded:

  Logical, whether each event is unrecorded.

- tobs:

  Observation time on the same scale as `true_ev`.

- real_time:

  Logical, whether the fit is in real time.

## Value

A list of numeric vectors `estimate`, `lower` and `upper`.
