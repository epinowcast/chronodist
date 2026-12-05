# Stan expressions for each event's missingness probability in row `i`

Stan expressions for each event's missingness probability in row `i`

## Usage

``` r
.cd_stan_pmiss_at(pmiss, n_e)
```

## Arguments

- pmiss:

  Missingness dpar names, as in
  [`.cd_pmiss_names()`](https://samabbott.co.uk/chronodist/reference/dot-cd_pmiss_names.md).

- n_e:

  Number of events.

## Value

One Stan expression per event, `-1` for every event outside real time.
