# Stan code returning one of several values by an index

Stan code returning one of several values by an index

## Usage

``` r
.edt_stan_cases(index, values)
```

## Arguments

- index:

  Name of the index.

- values:

  Stan expressions, one for each value of the index from 1.

## Value

Stan code as a string: one `if` per value but the last, which is
returned otherwise.
