# Look up a daily table at integer offsets

Look up a daily table at integer offsets

## Usage

``` r
.edt_lookup(tab, x, cdf = FALSE)
```

## Arguments

- tab:

  A draw by day matrix over offsets `0` to `ncol(tab) - 1`.

- x:

  Integer offsets.

- cdf:

  Whether `tab` is cumulative. A pmf is `0` outside its support. A CDF
  is `0` below it and `1` from its last offset on.

## Value

A draw by offset matrix.
