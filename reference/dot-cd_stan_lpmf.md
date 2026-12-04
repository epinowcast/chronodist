# The `chronodist` lpmf for a given data set

A vectorised lpmf. Each delay's daily pmf is built with
`primarycensored` once per stratum of rows sharing their distributional
parameters, then every row's recorded dates are passed to
`chronodist_ll()` and weighted by how many individuals share them.

## Usage

``` r
.cd_stan_lpmf(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

## Value

Stan code as a string.
