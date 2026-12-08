# Parameters fixed unless the formula names them

The one list of distributional parameters that are fixed at a value
unless the model formula frees them.
[`.edt_fix_dpars()`](https://epidisttree.epinowcast.org/reference/dot-edt_fix_dpars.md)
applies it when the formula is built. Each per-event offset of `perror`
and `pmiss` is fixed at `0`, and freed by a formula of its own. When
every row has `obs_date = Inf`, `pmiss` is fixed at `0.5` too (see
[`.edt_uncensored()`](https://epidisttree.epinowcast.org/reference/dot-edt_uncensored.md)),
and freed by a formula for it or for any of its offsets. Add a parameter
here to make it optional in the same way.

## Usage

``` r
.edt_fixed_dpars(data)
```

## Arguments

- data:

  An `epidist_tree_model`.

## Value

A named list, one element per parameter, each a list with `value`, the
value it is fixed at, and `freed_by`, the parameters whose formulas free
it.
