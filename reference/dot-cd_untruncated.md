# Whether no row of a line list is truncated

Without truncation `pmiss` only adds a constant to the log likelihood,
so the value it is fixed at does not matter. The model vignette's
missingness section shows why.

## Usage

``` r
.cd_untruncated(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

## Value

`TRUE` when every row has `obs_date = Inf`.
