# Covariates derived from the pathway

A covariate is derived from the pathway when it is the pathway column,
or when it is constant within each pathway among rows with one possible
pathway and differs between pathways.

## Usage

``` r
.edt_pathway_covariates(data, vars)
```

## Arguments

- data:

  An `epidist_tree_model`.

- vars:

  Covariate names to check.

## Value

The derived covariates, with attribute `values`, a list with each
derived covariate's value for each pathway, named by pathway.
