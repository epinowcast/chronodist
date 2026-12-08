# `brms` parameters of a delay family from its mean and sd

`brms` parameters of a delay family from its mean and sd

## Usage

``` r
.edt_from_moments(family, mean, sd)
```

## Arguments

- family:

  Family name.

- mean, sd:

  Mean and standard deviation.

## Value

A named list of the family's parameters, or `NULL` for a family whose
parameters the mean and standard deviation do not fix.
