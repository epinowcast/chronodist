# A distributional parameter on every row

`brms` evaluates a parameter with a Gaussian process on all rows at
once, so it is evaluated once and kept in the cache of the `brms` row
methods (see
[`.cd_brms_cache()`](https://chronodist.epinowcast.org/reference/dot-cd_brms_cache.md))
for the rows that follow.

## Usage

``` r
.cd_whole_dpar(prep, dpar)
```

## Arguments

- prep:

  A `brmsprep` object.

- dpar:

  Parameter name.

## Value

A draws by rows matrix.
