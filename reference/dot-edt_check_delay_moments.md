# Check the parameters and moments of each simulated delay

Each delay takes its parameters from `dpars` when it is named there.
Otherwise it takes its mean and standard deviation.

## Usage

``` r
.edt_check_delay_moments(delays, mean, sd, dpars)
```

## Arguments

- delays:

  A `epidisttree_delays` object with families.

- mean, sd:

  `NULL` or numeric vectors with one value per delay. A delay named in
  `dpars` may have `NA`.

- dpars:

  `NULL`, or a list named by delay of named lists of family parameters.

## Value

`dpars` as a list with one element per delay, `NULL` where the delay is
given by moments, and `mean` and `sd` with one value per delay.
