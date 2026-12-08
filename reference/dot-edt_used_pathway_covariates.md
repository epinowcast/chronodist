# Covariates derived from the pathway that the parameters use

Only parameters other than the pathway probabilities count, as the
pathway probabilities are those of a row before its pathway is known.

## Usage

``` r
.edt_used_pathway_covariates(data, formula)
```

## Arguments

- data:

  An `epidist_tree_model`.

- formula:

  The model formula.

## Value

As
[`.edt_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_covariates.md),
or an empty vector when no parameter mixes over pathways.
