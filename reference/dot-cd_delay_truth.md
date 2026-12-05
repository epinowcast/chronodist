# True values of one delay

Gives the delay's mean and standard deviation and, for the families
[`.cd_from_moments()`](https://samabbott.co.uk/chronodist/reference/dot-cd_from_moments.md)
can invert, its distributional parameters in `brms` names.

## Usage

``` r
.cd_delay_truth(true_values, delay, family)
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
