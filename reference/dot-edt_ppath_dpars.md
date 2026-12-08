# Pathway probability parameter names

Each pathway but the first has a parameter, `ppath` followed by the
lower case letters of its name. It is the log-odds of that pathway
against the first, as in the softmax of `brms`'s `categorical` family.

## Usage

``` r
.edt_ppath_dpars(pathways)
```

## Arguments

- pathways:

  Pathway names, in the order of the delay structure.

## Value

The parameter names, empty with one pathway.
