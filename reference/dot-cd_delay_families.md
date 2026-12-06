# The family of each delay

`family` is the family of every delay, except those named in its
`delay_families` element (see
[`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md)).

## Usage

``` r
.cd_delay_families(family, delays)
```

## Arguments

- family:

  A family, or the output of
  [`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md).

- delays:

  A `chronodist_delays` object.

## Value

A list with the resolved family of each delay.
