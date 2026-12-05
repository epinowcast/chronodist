# Reference time of the root prior of each row

Under a growth prior the observation time. Otherwise the first day of
the root window, `date_min`. Without a window, or where the window
starts before any root the likelihood reaches, a day before every such
root, so rows with the same dates share it.

## Usage

``` r
.cd_tref(tobs, start, depth, max_delay, growth, root_curve, has_window)
```

## Arguments

- tobs:

  Observation times relative to each row's anchor.

- start:

  First day of the window relative to each row's anchor.

- depth:

  Depth of each row's pathway.

- max_delay:

  Maximum delay.

- growth, root_curve:

  Whether the root prior grows, or is a curve.

- has_window:

  Whether the fit has a root window.

## Value

An integer vector.
