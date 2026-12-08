# Covariates of a fit derived from the pathway

A fit whose parameters use covariates derived from the pathway has a row
for each pathway of each individual (see
[`.cd_pathway_rows()`](https://chronodist.epinowcast.org/reference/dot-cd_pathway_rows.md)).
These covariates are the columns that differ between the rows of an
individual, other than the model's own.

## Usage

``` r
.cd_fit_pathway_covariates(object)
```

## Arguments

- object:

  A fit of an `epidist_chronodist_model`.

## Value

As
[`.cd_pathway_covariates()`](https://chronodist.epinowcast.org/reference/dot-cd_pathway_covariates.md).
