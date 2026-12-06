# Put the strata of each row before its draws

Put the strata of each row before its draws

## Usage

``` r
.cd_with_strata(draws, strata, i)
```

## Arguments

- draws:

  Draws of one row of `newdata`.

- strata:

  `NULL` or the strata columns of `newdata`.

- i:

  The row of `newdata`.

## Value

`draws`, with the row's strata columns first.
