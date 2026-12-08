# Distributional parameters of an error family

A Laplace kernel takes `errorscale` and a normal kernel `errorsd`, each
with a log link. A mixture takes a mixing weight for each family but the
first, which is the reference, as in
[`brms::mixture()`](https://paulbuerkner.com/brms/reference/mixture.html).
The weights are named by family, such as `errorthetalaplace`, as `brms`
keeps names that end in a number for its own mixtures.

## Usage

``` r
.edt_error_dpars(error)
```

## Arguments

- error:

  The error family, as in
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md).

## Value

A list of `dpars` and `links`, the `sizes` (the kernel parameters) and
`size`, the kernel parameter of each family (`NA` for `"uniform"`), and
`theta`, the mixing weight of each family (`NA` for the first).
