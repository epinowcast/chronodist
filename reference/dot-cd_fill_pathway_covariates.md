# Fill in the pathway covariates of rows with several possible pathways

A covariate derived from the pathway (see
[`.cd_pathway_covariates()`](https://chronodist.epinowcast.org/reference/dot-cd_pathway_covariates.md))
is unknown for a row with more than one possible pathway. The row takes
the value of its first possible pathway, which is the pathway of its own
row in
[`.cd_pathway_rows()`](https://chronodist.epinowcast.org/reference/dot-cd_pathway_rows.md).

## Usage

``` r
.cd_fill_pathway_covariates(data, covs)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

- covs:

  The covariates the model uses.

## Value

`data` with the derived covariates of these rows filled in.
