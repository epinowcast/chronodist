# An integer array `stanvar` that `reduce_sum` threading can pass on

`brms` infers a stanvar's Stan type from its R storage mode and length,
so it declares a multi-dimensional integer array as a flat one and
passes it to `partial_log_lik_lpmf` as the wrong type. The declaration
is written with the dimensions' names, so Stan checks the data against
the scalars and the code does not depend on the data's size. The
`pll_args` type comes from the number of dimensions.

## Usage

``` r
.edt_int_array_stanvar(x, name, dims, sizes = list())
```

## Arguments

- x:

  The data, as integers.

- name:

  The Stan name.

- dims:

  The Stan dimensions, for example `"edt_G, edt_E"`.

- sizes:

  A list of the values the names in `dims` take. Each dimension of `x`
  must equal its size.

## Value

A `stanvars` object.
