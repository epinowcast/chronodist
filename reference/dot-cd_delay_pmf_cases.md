# One case per delay of `chronodist_delay_pmf_k()`

Each delay's `primarycensored` parameters, which may be a different
parameterisation from the family's own Stan density, as for the Stacy
form of gengamma, written in terms of the model's distributional
parameters on row `i`.

## Usage

``` r
.cd_delay_pmf_cases(data, spec)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

- spec:

  The model's parameters from
  [`.cd_dpar_spec()`](https://samabbott.co.uk/chronodist/reference/dot-cd_dpar_spec.md).

## Value

Stan code as a string.
