# Default priors of each delay, from `epidist`

Takes
[`epidist::epidist_family_prior()`](https://epidist.epinowcast.org/reference/epidist_family_prior.html)
for each delay's family and renames its parameters to the delay's.
Parameters it gives no prior get weakly informative defaults.

## Usage

``` r
.cd_delay_priors(delays)
```

## Arguments

- delays:

  A `chronodist_delays` object.

## Value

A `brmsprior`.
