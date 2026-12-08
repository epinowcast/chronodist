# Covariates of a fit derived from the pathway

A fit whose parameters use covariates derived from the pathway has a row
for each pathway of each individual (see
[`.edt_pathway_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_rows.md)).
These covariates are the columns that differ between the rows of an
individual, other than the model's own.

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
