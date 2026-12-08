# A distributional parameter on every row

`brms` evaluates a parameter with a Gaussian process on all rows at
once, so it is evaluated once and kept in the cache of the call (see
[`.edt_cache_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_cache_of.md))
for the rows that follow.

## Usage

``` r
.edt_whole_dpar(prep, dpar)
```

## Arguments

- prep:

  A `brmsprep` object.

- dpar:

  Parameter name.

## Value

A draws by rows matrix.
