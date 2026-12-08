# An error kernel

The probability that a wrong date records the true date `u` as `y`. It
is proportional to the weight of the shift `|y - u|` over the days of
the window `1` to `W` days from `u`, and is `0` elsewhere.

## Usage

``` r
.edt_kernel(y, u, tref, win, lw, W)
```

## Arguments

- y:

  The recorded date.

- u:

  True dates.

- lw:

  Output of
  [`.edt_kernel_lw()`](https://epidisttree.epinowcast.org/reference/dot-edt_kernel_lw.md).

- W:

  Largest shift in days.

## Value

A draw by true date matrix.
