# Expected number of recorded dates of one row

`sum_e F_e(x) (1 - pmiss_e) / (1 - h(x))`, each part averaged over the
root's posterior, where the root falls `x` days before the observation
time, `F_e` is the cdf of the delays from the root to `e` and `h` is
from
[`.edt_none_recorded_root()`](https://epidisttree.epinowcast.org/reference/dot-edt_none_recorded_root.md).
With `pmiss` fixed and no censoring the likelihood takes the recorded
events as given, so the count is theirs.

## Usage

``` r
.edt_epred_row(rw)
```

## Arguments

- rw:

  One row, from
  [`.edt_prep_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_row.md),
  with no entry event.

## Value

A vector with one value per draw.
