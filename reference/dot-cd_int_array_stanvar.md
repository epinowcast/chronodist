# An integer array `stanvar` that `reduce_sum` threading can pass on

brms guesses the type of a stanvar passed to `partial_log_lik_lpmf` from
its data, so gives multi-dimensional arrays and arrays of length one the
wrong type. The type is given here.

## Usage

``` r
.cd_int_array_stanvar(x, name, dims)
```

## Arguments

- x:

  The data.

- name:

  The Stan name.

- dims:

  The Stan dimensions, for example `"cd_G, cd_E"`.

## Value

A `stanvars` object.
