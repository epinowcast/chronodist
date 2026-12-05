# The `chronodist` lpmf for a given data set

A vectorised lpmf. Each delay's daily pmf and CDF are built with
`primarycensored` once per stratum of rows sharing their distributional
parameters, along with the pmf and CDF of each pair of delays in
sequence that the closed form needs. Every row's recorded dates are
passed to `chronodist_closed_ll()` where its pathway allows, and to the
grid likelihood `chronodist_ll()` otherwise, and weighted by how many
individuals share them.

## Usage

``` r
.cd_stan_lpmf(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

## Value

Stan code as a string.
