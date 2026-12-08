# Give each individual a row for each pathway

When a parameter uses a covariate derived from the pathway, each
individual's parameters differ by pathway. Each individual then has one
row for each pathway, with that pathway's covariates. The row of the
individual's own pathway (for a row with several possible pathways, its
first) keeps its count, and the others have a count of `0`. Rows of the
same individual share `edt_unit`.

## Usage

``` r
.edt_pathway_rows(agg, derived, n_g)
```

## Arguments

- agg:

  Aggregated model data.

- derived:

  Output of
  [`.edt_used_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_used_pathway_covariates.md).

- n_g:

  The number of pathways.

## Value

`agg` with the rows for each pathway, and `edt_unit`.
