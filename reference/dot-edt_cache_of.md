# The cache shared by the rows of a call

The row methods are called once per row with the same `prep`, so the
delay pmfs of every row are built on the first row and found again by
the rows that follow. The cache is the environment `edt_cache` of `prep`
where the package prepares it, and otherwise the one held by the family
for `brms` calls, which pass the row methods nothing else. It holds the
pmfs of one `prep` only. It is emptied when its `prep` changes, see
[`.edt_cache_sync()`](https://epidisttree.epinowcast.org/reference/dot-edt_cache_sync.md),
and by the row methods after the last row.

## Usage

``` r
.edt_cache_of(prep)
```

## Arguments

- prep:

  A `brmsprep` object.

## Value

An environment, or `NULL` for a family without one, when each row builds
its own pmfs.
