# True values of one delay's panel, as plotted

For `type = "parameters"` these are the plotted parameters' true values,
and for `type = "delay"` the true density over the panel's delays.

## Usage

``` r
.edt_panel_truth(true_values, delay, family, type, p)
```

## Arguments

- true_values:

  `NULL` or a data frame with columns `delay`, `mean` and `sd`.

- delay:

  Name of the delay.

- family:

  Family name.

- type:

  Plot type.

- p:

  The panel's plot from `epidist`.

## Value

A data frame, or `NULL`. It warns when a delay has true values that
cannot be drawn.
