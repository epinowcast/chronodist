# Whether a `brmsprep` fixes the missingness probability of every event

True when `pmiss` is one fixed value and every per-event offset of it is
fixed at `0`.

## Usage

``` r
.edt_pmiss_fixed(prep, offsets)
```

## Arguments

- prep:

  A `brmsprep` object.

- offsets:

  The `pmiss` offset of each event.

## Value

`TRUE` or `FALSE`.
