# The `chronodist` lpmf for a given data set

A vectorised lpmf. Each delay's daily pmf and CDF are built with
`primarycensored` once per stratum of rows sharing their distributional
parameters, along with the pmf and CDF of each pair of delays in
sequence that the closed form needs. So is the log probability of being
in the line list for each pathway, `chronodist_cond_lnorm()`, which does
not depend on a row's dates or observation time. Every row's recorded
dates are passed to `chronodist_closed_ll()` where its pathway allows,
and to the grid likelihood `chronodist_ll()` otherwise, less that log
probability, and weighted by how many individuals share them.

## Usage

``` r
.cd_stan_lpmf(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

## Value

Stan code as a string.
