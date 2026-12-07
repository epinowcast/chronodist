# Distributional parameters of a `chronodist` model

Distributional parameters of a `chronodist` model

## Usage

``` r
.cd_dpar_spec(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

## Value

A list with `dpars`, `links`, `lb`, `ub`, `delay` (the parameter names
of each delay) and `offsets` (the per-event offsets of `perror` and
`pmiss`, from
[`.cd_offset_dpars()`](https://samabbott.co.uk/chronodist/reference/dot-cd_offset_dpars.md)).
