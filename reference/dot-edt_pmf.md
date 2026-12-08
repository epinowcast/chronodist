# Daily delay pmfs for a set of draws

Daily delay pmfs for a set of draws

## Usage

``` r
.edt_pmf(family, dpars, D, width = D, pgrowth = NULL)
```

## Arguments

- family:

  Delay family name.

- dpars:

  A list of vectors of the delay's parameters, in family order.

- D:

  Maximum delay. The pmf covers `0` to `D - 1` days.

- width:

  Number of days returned. Days from `D` on are zero.

- pgrowth:

  Optional vector of growth rates for an exponential growth primary
  event distribution.

## Value

A matrix with one row per draw and `width` columns.
