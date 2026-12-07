# Draw wrong dates from an error family

Each wrong date takes an error family with the mixing weights `theta`. A
uniform wrong date keeps its draw from `wrong`. A kernel moves the true
date by `k` days, for `k` from `1` to `W` within `first` to `last`, as
in
[`.cd_kernel()`](https://samabbott.co.uk/chronodist/reference/dot-cd_kernel.md).

## Usage

``` r
.cd_draw_wrong(wrong, true, first, last, kinds, theta, errorscale, errorsd, W)
```

## Arguments

- wrong:

  Wrong dates drawn uniformly.

- true:

  True dates.

- first, last:

  First and last day a wrong date can take.

- kinds:

  The error families, as in
  [`chronodist_family()`](https://samabbott.co.uk/chronodist/reference/chronodist_family.md).

- theta:

  A date by family matrix of mixing weights.

- errorscale, errorsd:

  Kernel parameters, one per date. `NULL` when the kernel is not in
  `kinds`.

- W:

  Largest shift of a kernel.

## Value

Wrong dates, one per true date.
