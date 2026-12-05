# The `chronodist` lpmf for a given data set

A vectorised lpmf. Each delay's daily pmf and CDF are built with
`primarycensored` once per stratum of rows sharing their distributional
parameters, along with the pmf and CDF of each pair of delays in
sequence that the closed form needs. So is the log probability of being
in the line list for each pathway, `chronodist_cond_lnorm()`, which does
not depend on a row's dates or observation time. Every row's recorded
dates are passed to `chronodist_closed_ll()` where its pathway allows,
and to the grid likelihood `chronodist_ll()` otherwise, less that log
probability, and weighted by how many individuals share them. What the
closed form needs from each row's dates is built once in R
([`.cd_row_index()`](https://samabbott.co.uk/chronodist/reference/dot-cd_row_index.md)),
so each row only looks it up.

## Usage

``` r
.cd_stan_lpmf(data, profile = getOption("chronodist.profile", FALSE))
```

## Arguments

- data:

  An `epidist_chronodist_model`.

- profile:

  Whether to add Stan
  [`profile()`](https://rdrr.io/r/stats/profile.html) blocks.

## Value

Stan code as a string.

## Details

With `options(chronodist.profile = TRUE)` each stage is wrapped in a
Stan [`profile()`](https://rdrr.io/r/stats/profile.html) block, so its
time shows in `cmdstanr`'s `$profiles()`.
