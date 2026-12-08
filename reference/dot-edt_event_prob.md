# A probability of each event on one row of a `brmsprep`

The shared probability, moved for each event by its offset on the logit
scale, as in the Stan code. Events whose offset is fixed at `0` take the
shared probability as it is.

## Usage

``` r
.edt_event_prob(prep, dpar, offsets, i)
```

## Arguments

- prep:

  A `brmsprep` object.

- dpar:

  The shared parameter, `"perror"` or `"pmiss"`.

- offsets:

  The offset parameter of each event, in event order.

- i:

  Row.

## Value

A vector of draws when every offset is fixed at `0`, and a draw by event
matrix otherwise.
