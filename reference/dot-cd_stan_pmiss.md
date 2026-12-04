# Stan expression for the missingness vector of row `i`

Stan expression for the missingness vector of row `i`

## Usage

``` r
.cd_stan_pmiss(pmiss, n_e)
```

## Arguments

- pmiss:

  Missingness dpar names, as in
  [`.cd_pmiss_names()`](https://samabbott.co.uk/chronodist/reference/dot-cd_pmiss_names.md).

- n_e:

  Number of events.

## Value

Stan code giving a vector with one probability per event, or `-1` for
every event outside real time.
