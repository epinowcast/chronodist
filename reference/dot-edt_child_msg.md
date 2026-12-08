# Message from a child of the root, in closed form

For a leaf `x` with parent date `s`:
`A_x f_x(d_x - s) + B_x F_x(T - s) + C_x (1 - F_x(T - s))`. For an event
`h` with one leaf `x` below it, `h` is pinned to its record or free:
`A_h f_h(d_h - s) m_x(d_h) + B_h [A_x f_hx(d_x - s) + B_x F_hx(T - s) + C_x (F_h(T - s) - F_hx(T - s))] + C_h C_x (1 - F_h(T - s))`,
where `f` and `F` are delay pmfs and CDFs, `f_hx` and `F_hx` those of
the sum of the two delays, and `m_x` the leaf's own message.

## Usage

``` r
.edt_child_msg(e, s, ctx)
```

## Arguments

- e:

  The child event.

- s:

  Root dates.

- ctx:

  Row context built by
  [`.edt_closed()`](https://epidisttree.epinowcast.org/reference/dot-edt_closed.md).

## Value

A draw by root date matrix.
