# Default priors of the `chronodist` model

The one place the model's default priors are set, on the link scale of
each parameter. They are listed in
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md).

## Usage

``` r
.cd_priors()
```

## Value

A named list of prior strings: `delay_mu` and `delay_other` for delay
parameters without an `epidist` family prior, `perror`, `pmiss` (each
missingness probability), `pgrowth` and `lroot_sds` (the standard
deviation of the root curve smooth).
