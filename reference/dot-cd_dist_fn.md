# R distribution function of a delay family

Takes the distribution function from `primarycensored` with
[`primarycensored::pcd_dist_name()`](https://primarycensored.epinowcast.org/reference/pcd_dist_name.html).
`primarycensored` has no R function for the generalised gamma, so it
comes from `flexsurv`, in the Prentice form
[`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html)
uses. `epidist` has the same lookup internally; this and
[`.cd_native()`](https://samabbott.co.uk/chronodist/reference/dot-cd_native.md)
can go once it exports it (epinowcast/epidist#832).

## Usage

``` r
.cd_dist_fn(family, type = "p")
```

## Arguments

- family:

  Family name.

- type:

  One of `"p"`, `"d"`, `"q"` or `"r"`.

## Value

A function.
