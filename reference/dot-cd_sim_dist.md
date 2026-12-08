# A delay's random generator and native parameters

The parameters are `dpars` when given, and otherwise follow from `mean`
and `sd`. Only the families whose parameters the mean and standard
deviation fix, see
[`.cd_from_moments()`](https://chronodist.epinowcast.org/reference/dot-cd_from_moments.md),
can be given by moments.

## Usage

``` r
.cd_sim_dist(family, mean, sd, dpars = NULL)
```

## Arguments

- family:

  Delay family.

- mean, sd:

  Mean and standard deviation.

- dpars:

  `NULL`, or a named list of the family's parameters, with the names in
  `epidist::epidist_family_dist(family)$dpars`.

## Value

A list with `rdist`, a random generator, and `args`, its parameters.
