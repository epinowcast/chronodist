# Default priors of the `chronodist` model

The one place the model's default priors are set, on the link scale of
each parameter. They are listed in
[`as_epidist_chronodist_model()`](https://chronodist.epinowcast.org/reference/as_epidist_chronodist_model.md).

## Usage

``` r
.cd_priors()
```

## Value

A named list of prior strings: `delay_mu`, `delay_other`, `perror`,
`errorscale`, `errorsd`, `errortheta` (each mixing weight), `pmiss`,
`offset` (each per-event offset of `perror` and `pmiss`), `ppath` (each
pathway probability parameter), `pgrowth` and `lroot_sds`.
