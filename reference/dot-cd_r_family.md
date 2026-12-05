# R functions for a delay family

Maps a family's `brms` parameters to the native parameters of its R
distribution function, for post-processing.

## Usage

``` r
.cd_r_family(name)
```

## Arguments

- name:

  Family name.

## Value

A list with `pdist`, `ddist`, `native` (a function of the parameters in
family order), `mean` and `sd`.
