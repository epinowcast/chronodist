# Convert a `chronofix` delay map to `chronodist` delays

`chronofix` gives each group its own copy of a delay. Here a delay that
runs between the same events with the same family is shared across the
pathways it applies to, and pathway differences can be put in its
formula (for example `mu ~ pathway`).

## Usage

``` r
as_chronodist_delays(delay_map)
```

## Arguments

- delay_map:

  A `chronofix` delay map with columns `from`, `to`, `distribution`
  (`"gamma"` or `"log-normal"`) and optionally `group`.

## Value

A
[`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md)
object.

## See also

Other delays:
[`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md)

## Examples

``` r
delay_map <- data.frame(
  from = c("onset", "onset", "onset", "hosp"),
  to = c("report", "report", "hosp", "death"),
  group = c("community", "hospital", "hospital", "hospital"),
  distribution = "gamma"
)
as_chronodist_delays(delay_map)
#>    from     to  dist      name             pathway
#> 1 onset report gamma           community, hospital
#> 2 onset   hosp gamma onsethosp            hospital
#> 3  hosp  death gamma hospdeath            hospital
#>                                                                                                                                                                                                                family
#> 1 gamma, log, function (mu) , link(mu, link = slink), function (eta) , inv_link(eta, link = slink), mu, shape, real, 0, Inf, FALSE, NA, weights, subset, cens, trunc, mi, index, log, log, 0, , shape, shape ./ mu, 2
#> 2 gamma, log, function (mu) , link(mu, link = slink), function (eta) , inv_link(eta, link = slink), mu, shape, real, 0, Inf, FALSE, NA, weights, subset, cens, trunc, mi, index, log, log, 0, , shape, shape ./ mu, 2
#> 3 gamma, log, function (mu) , link(mu, link = slink), function (eta) , inv_link(eta, link = slink), mu, shape, real, 0, Inf, FALSE, NA, weights, subset, cens, trunc, mi, index, log, log, 0, , shape, shape ./ mu, 2
```
