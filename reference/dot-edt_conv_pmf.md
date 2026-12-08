# Daily pmf of the sum of two delays

The one convolution of the R reference code, as
`epidisttree_convolve_fwd()` is in Stan.

## Usage

``` r
.edt_conv_pmf(p1, p2)
```

## Arguments

- p1, p2:

  Draw by day pmf matrices from `0` days.

## Value

A draw by day matrix over `0` to `ncol(p1) + ncol(p2) - 2` days.
