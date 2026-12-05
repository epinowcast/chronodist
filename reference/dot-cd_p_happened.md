# Probability that each event has happened by the observation time

Probability that each event has happened by the observation time

## Usage

``` r
.cd_p_happened(true_ev, tobs, real_time)
```

## Arguments

- true_ev:

  A draw by event matrix of true dates.

- tobs:

  Observation time on the same scale.

- real_time:

  Whether the fit has an observation time.

## Value

One probability per event. Without an observation time every event is
assumed to have happened, so each is one.
