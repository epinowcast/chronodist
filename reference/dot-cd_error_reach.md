# Largest shift of an error kernel

Where each kernel falls below 1% of its peak at the median of the
default intercept prior of its parameter: `s log(100)` for a Laplace
kernel of scale `s` and `sd sqrt(2 log(100))` for a normal kernel,
rounded up. A mixture takes the largest. The reach is data in Stan, so
it is set when the family is built, from the default prior.

## Usage

``` r
.cd_error_reach(error)
```

## Arguments

- error:

  The error family, as in
  [`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md).

## Value

The reach in days, `0` without a kernel.
