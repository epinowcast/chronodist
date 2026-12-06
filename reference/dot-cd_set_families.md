# Give each delay its family

Give each delay its family

## Usage

``` r
.cd_set_families(delays, families)
```

## Arguments

- delays:

  A `chronodist_delays` object.

- families:

  A list with the resolved family of each delay, from
  [`.cd_delay_families()`](https://samabbott.co.uk/chronodist/reference/dot-cd_delay_families.md).

## Value

`delays` with the family name in `dist` and the family in `family`.
