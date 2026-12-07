# An error kernel

The probability that a wrong date records the true date `u` as `y`. It
is proportional to the weight of the shift `|y - u|` over the days of
the window `1` to `W` days from `u`, and is `0` elsewhere.

## Usage

``` r
.cd_kernel(y, u, tref, win, lw, W)
```

## Arguments

- y:

  The recorded date.

- u:

  True dates.

- lw:

  Output of
  [`.cd_kernel_lw()`](https://samabbott.co.uk/chronodist/reference/dot-cd_kernel_lw.md).

- W:

  Largest shift in days.

## Value

A draw by true date matrix.
