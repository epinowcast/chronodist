# Per-event offset parameter names

Each event has an offset to `perror` and to `pmiss` on the logit scale.

## Usage

``` r
.edt_offset_dpars(events)
```

## Arguments

- events:

  Event names.

## Value

A list with `perror` and `pmiss`, each the parameter name followed by
the lower case letters of each event name, in event order.
