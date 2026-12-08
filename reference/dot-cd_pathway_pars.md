# The parameters of an individual under each pathway

The parameters of an individual under each pathway

## Usage

``` r
.cd_pathway_pars(prep, comps, rw, cache = .cd_cache_of(prep))
```

## Arguments

- prep:

  A `brmsprep` object.

- comps:

  Output of
  [`.cd_unit_comps()`](https://chronodist.epinowcast.org/reference/dot-cd_unit_comps.md).

- rw:

  Output of
  [`.cd_prep_row()`](https://chronodist.epinowcast.org/reference/dot-cd_prep_row.md)
  for the individual's row.

- cache:

  An environment of delay pmfs, as for
  [`.cd_row_pars()`](https://chronodist.epinowcast.org/reference/dot-cd_row_pars.md).

## Value

A list with the parameters under each pathway, those of the individual's
own row for pathways without a component.
