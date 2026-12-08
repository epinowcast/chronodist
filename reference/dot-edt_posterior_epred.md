# Expected number of recorded dates for `brms`

The `posterior_epred` of the custom family: the expectation of the count
`posterior_predict` replicates, exact without an entry event (see
[`.edt_epred_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_epred_row.md)).
With an entry event it needs the joint probability that each event and
the entry event have happened, which the likelihood code does not
compute, so these rows average 100 replicates and carry Monte Carlo
noise.

## Usage

``` r
.edt_posterior_epred(prep, copies = 100L)
```

## Arguments

- prep:

  A `brmsprep` object.

- copies:

  Number of replicates averaged for each draw of a row with an entry
  event.

## Value

A matrix with one row per draw and one column per row of `prep`.
