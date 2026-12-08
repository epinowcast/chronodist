# The delay pmf of one row

The pmfs of every row are built together on the first row, one for each
set of rows with the same parameter draws, and kept in `cache`. Without
a cache the pmf of the row is built alone.

## Usage

``` r
.cd_delay_pmf(prep, k, i, cache)
```

## Arguments

- prep:

  A `brmsprep` object.

- k:

  The delay.

- i:

  Row of the fitted data.

- cache:

  An environment from
  [`.cd_cache_of()`](https://chronodist.epinowcast.org/reference/dot-cd_cache_of.md),
  or `NULL`.

## Value

A draws by days matrix.
