# Missingness dpar names of a `chronodist` model

Missingness dpar names of a `chronodist` model

## Usage

``` r
.cd_pmiss_names(data)
```

## Arguments

- data:

  An `epidist_chronodist_model`.

## Value

`character(0)` outside real time, `"pmiss"` when shared, or one name per
event, in event order.
