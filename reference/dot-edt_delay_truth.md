# True values of one delay

Gives the delay's mean and standard deviation and, for the families
[`.edt_from_moments()`](https://epidisttree.epinowcast.org/reference/dot-edt_from_moments.md)
can invert, its distributional parameters in `brms` names.

## Usage

``` r
.edt_delay_truth(true_values, delay, family)
```

## Arguments

- true_values:

  `NULL` or a data frame with columns `delay`, `mean` and `sd`.

- delay:

  Name of the delay.

- family:

  Family name.

## Value

A named numeric vector, or `NULL` when `true_values` does not give the
delay.
