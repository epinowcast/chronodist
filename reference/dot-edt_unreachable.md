# Rows no true dates can explain with every error within a reach

Every delay's pmf is positive from `0` to its maximum delay less one, so
a row has positive likelihood under a kernel-only error family exactly
when some true dates give every delay in that range and put every
recorded date within `reach` of its true date. On a tree this is checked
leaf to root: each event's feasible true dates are an interval, narrowed
by its recorded date and by its children. An individual can be explained
when any of its possible pathways can. The limits of the root window and
the observation time are not used, so a row this flags cannot be
explained, while a row it passes may still fail on those limits.

## Usage

``` r
.edt_unreachable(data, reach)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- reach:

  The kernel's reach in days, from the prior the fit uses.

## Value

A logical vector over the rows of `data`, `TRUE` where no true dates can
explain the row.
