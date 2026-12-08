# Covariates derived from the pathway that the parameters use

Only parameters other than the pathway probabilities count, as the
pathway probabilities are those of a row before its pathway is known.

## Usage

``` r
.cd_used_pathway_covariates(data, formula)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

- formula:

  The model formula.

## Value

As
[`.cd_pathway_covariates()`](https://chronodist.epinowcast.org/reference/dot-cd_pathway_covariates.md),
or an empty vector when no parameter mixes over pathways.
