# Data with the pathway covariates of a fit

Rows with several possible pathways take their first possible pathway's
value of each covariate derived from the pathway. With `copies`, each
individual then has a row for each pathway, as in the fit (see
[`.edt_pathway_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_rows.md)).

## Usage

``` r
.edt_pathway_data(object, data, copies = TRUE)
```

## Arguments

- object:

  A fit of an `epidist_tree_model`.

- data:

  An `epidist_tree_model`.

- copies:

  Whether to add a row for each pathway.

## Value

`data` with these covariates.
