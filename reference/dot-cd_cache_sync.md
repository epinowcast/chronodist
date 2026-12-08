# Empty a cache unless it holds the pmfs of this `prep`

The parameters of `prep` are compared by value, which is quick for the
same object.

## Usage

``` r
.cd_cache_sync(cache, prep)
```

## Arguments

- cache:

  An environment from
  [`.cd_cache_of()`](https://chronodist.epinowcast.org/reference/dot-cd_cache_of.md),
  or `NULL`.

- prep:

  A `brmsprep` object.

## Value

`cache`, invisibly.
