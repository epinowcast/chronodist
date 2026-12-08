# The delay pmfs of every row of a `prep`

Rows with the same parameter draws share a pmf, as in the Stan code, so
the number of pmfs built is the number of distinct rows of parameters.

## Usage

``` r
.edt_delay_strata(prep, k)
```

## Arguments

- prep:

  A `brmsprep` object.

- k:

  The delay.

## Value

A list with `index`, the pmf of each row, and `pmf`, a list of draws by
days matrices.
