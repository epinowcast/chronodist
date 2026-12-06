# Check if an object is an `epidist_chronodist_model`

Check if an object is an `epidist_chronodist_model`

## Usage

``` r
is_epidist_chronodist_model(data)
```

## Arguments

- data:

  An object.

## Value

A logical.

## See also

Other chronodist_model:
[`as_epidist_chronodist_model()`](https://samabbott.co.uk/chronodist/reference/as_epidist_chronodist_model.md)

## Examples

``` r
delays <- chronodist_delays("onset", "report")
ll <- data.frame(
  onset = as.Date(c("2025-01-01", "2025-01-03")),
  report = as.Date(c("2025-01-04", "2025-01-06"))
)
is_epidist_chronodist_model(as_epidist_chronodist_model(ll, delays))
#> ℹ Using a `max_delay` of 7 days, 2 times the longest recorded delay (the
#>   largest 95th percentile of each delay).
#>   Raise `max_delay` if a delay may be longer, or lower it to fit faster.
#> [1] TRUE
is_epidist_chronodist_model(ll)
#> [1] FALSE
```
