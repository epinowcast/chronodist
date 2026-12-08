# Covariates of a fit derived from the pathway

A fit whose parameters use covariates derived from the pathway has a row
for each pathway of each individual (see
[`.edt_pathway_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_rows.md)),
and each row holds the covariates of its own pathway. So these
covariates are those the parameters other than the pathway probabilities
use that are constant within each pathway and differ between pathways,
as
[`.edt_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_covariates.md)
finds them in the data. The fitted data hold only the model's columns,
so they are read from these.

## Usage

``` r
.edt_fit_pathway_covariates(object)
```

## Arguments

- object:

  A fit of an `epidist_tree_model`.

## Value

As
[`.edt_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_covariates.md).
