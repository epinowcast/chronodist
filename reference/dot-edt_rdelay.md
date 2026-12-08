# Draw daily delays from a mean and standard deviation, or parameters

Draws double censored, truncated delays with
[`primarycensored::rpcens()`](https://primarycensored.epinowcast.org/reference/rprimarycensored.html),
matching the daily pmf the likelihood builds with
[`primarycensored::dpcens()`](https://primarycensored.epinowcast.org/reference/dprimarycensored.html):
a primary event window and a secondary event window of one day, and
truncation at `max_delay`. The primary event is uniform within its day,
or follows
[`primarycensored::rexpgrowth()`](https://primarycensored.epinowcast.org/reference/expgrowth.html)
when `pgrowth` is not zero.

## Usage

``` r
.edt_rdelay(
  n,
  family,
  mean = NA,
  sd = NA,
  max_delay = Inf,
  pgrowth = 0,
  dpars = NULL
)
```

## Arguments

- n:

  Number of draws.

- family:

  Delay family.

- mean, sd:

  Mean and standard deviation, used when `dpars` is `NULL`.

- max_delay:

  Delays are truncated to `0` to `max_delay - 1` days.

- pgrowth:

  Exponential growth rate of the primary event within its day.

- dpars:

  `NULL`, or a named list of the family's parameters in the names of
  [`epidist::epidist_family_dist()`](https://epidist.epinowcast.org/reference/epidist_family_dist.html),
  which replaces `mean` and `sd`.

## Value

An integer-valued numeric vector of delays in days.
