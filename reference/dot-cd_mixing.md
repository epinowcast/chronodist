# Whether a model mixes over pathways

The pathway probabilities are in the model when some `ppath` parameter
is not fixed, which is when some row has more than one possible pathway
or the formula names one (see
[`.cd_fixed_dpars()`](https://chronodist.epinowcast.org/reference/dot-cd_fixed_dpars.md)).

## Usage

``` r
.cd_mixing(data)
```

## Arguments

- data:

  An `epidist_chronodist_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

## Value

`TRUE` or `FALSE`.
