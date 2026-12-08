# Data with the pathway covariates of a fit

Rows with several possible pathways take their first possible pathway's
value of each covariate derived from the pathway. With `copies`, each
individual then has a row for each pathway, as in the fit (see
[`.cd_pathway_rows()`](https://chronodist.epinowcast.org/reference/dot-cd_pathway_rows.md)).

## Usage

``` r
.cd_pathway_data(object, data, copies = TRUE)
```

## Arguments

- object:

  A fit of an `epidist_chronodist_model`.

- data:

  An `epidist_chronodist_model`.

- copies:

  Whether to add a row for each pathway.

## Value

`data` with these covariates.
