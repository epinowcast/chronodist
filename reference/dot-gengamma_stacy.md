# Generalised gamma parameters in the Stacy form

[`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html)
uses the Prentice form of
[`flexsurv::dgengamma()`](https://chjackson.github.io/flexsurv/reference/GenGamma.html).
`primarycensored` and
[`flexsurv::pgengamma.orig()`](https://chjackson.github.io/flexsurv/reference/GenGamma.orig.html)
use the Stacy form, which needs `Q > 0`.

## Usage

``` r
.gengamma_stacy(mu, sigma, Q)
```

## Arguments

- mu, sigma, Q:

  Prentice parameters.

## Value

A list with `shape`, `scale` and `k`.
