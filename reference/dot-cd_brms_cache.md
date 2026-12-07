# The delay pmf cache of the `brms` row methods

`brms` calls the family's `log_lik` and `posterior_predict` methods once
per row, with nothing to carry a cache between rows, so they share this
one. It lives in the namespace rather than the family, so it is not
saved with a fit, and it is emptied once it holds 100 pmfs. The other
callers of
[`.cd_row_pars()`](https://chronodist.epinowcast.org/reference/dot-cd_row_pars.md)
pass their own cache.

## Usage

``` r
.cd_brms_cache()
```

## Value

An environment.
