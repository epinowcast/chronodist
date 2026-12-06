# Convert a `chronofix` delay map to `chronodist` delays

`chronofix` gives each group its own copy of a delay. Here a delay that
runs between the same events is shared across the pathways it applies
to, and pathway differences can be put in its formula (for example
`mu ~ pathway`).

## Usage

``` r
as_chronodist_delays(delay_map)
```

## Arguments

- delay_map:

  A `chronofix` delay map with columns `from` and `to`, and optionally
  `group` and `distribution`.

## Value

A
[`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md)
object.

## Details

The delay map's `distribution` column is not used, as the families are
set when fitting. Pass them to
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
with
[`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md),
as in its examples.

## See also

Other delays:
[`chronodist_delays()`](https://samabbott.co.uk/chronodist/reference/chronodist_delays.md),
[`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md)

## Examples

``` r
delay_map <- data.frame(
  from = c("onset", "onset", "onset", "hosp"),
  to = c("report", "report", "hosp", "death"),
  group = c("community", "hospital", "hospital", "hospital"),
  distribution = "gamma"
)
as_chronodist_delays(delay_map)
#>    from     to        name             pathway
#> 1 onset report onsetreport community, hospital
#> 2 onset   hosp   onsethosp            hospital
#> 3  hosp  death   hospdeath            hospital
```
