# Covariates derived from the pathway in data with a pathway column

As
[`.edt_fit_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_fit_pathway_covariates.md),
from the data and formula, for data such as a fit's that hold
`edt_pathway` but not the individual of each row.

## Usage

``` r
.edt_data_pathway_covariates(data, formula, pathways)
```

## Arguments

- data:

  Data with an `edt_pathway` column.

- formula:

  The model formula.

- pathways:

  The pathway names.

## Value

As
[`.edt_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_covariates.md).
