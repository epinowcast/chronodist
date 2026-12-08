# Whether a model mixes over pathways

The pathway probabilities are in the model when some `ppath` parameter
is not fixed, which is when some row has more than one possible pathway
or the formula names one (see
[`.edt_fixed_dpars()`](https://epidisttree.epinowcast.org/reference/dot-edt_fixed_dpars.md)).

## Usage

``` r
.edt_mixing(data)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

## Value

`TRUE` or `FALSE`.
