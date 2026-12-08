# Tables the closed-form likelihood sums the root's date with

Each message to the root is a sum of terms, each a coefficient times a
basis function of the root date: a delay pmf or CDF, or the pmf or CDF
of a pair of delays in sequence. Basis functions are numbered pmfs
`1:K`, CDFs `K + 1:K`, pair pmfs `2K + 1:P` and pair CDFs
`2K + P + 1:P`. With two children of the root, the sum over the root's
date of a product of two terms is a lag table when one term is a pmf
(`lags`), and a tail sum of a CDF or of the product of two CDFs
otherwise (`tails`, with `0` for a single CDF). Only the combinations
some pathway needs are listed. For rows far from their observation time
every CDF term is one, so without near rows no CDF tables are needed.

## Usage

``` r
.edt_tables(st, n_k, near, pairs = .edt_pairs(st))
```

## Arguments

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- n_k:

  Number of delays.

- near:

  Whether any row is near its observation time.

- pairs:

  Output of
  [`.edt_pairs()`](https://epidisttree.epinowcast.org/reference/dot-edt_pairs.md).

## Value

A list with `lags` and `tails`, two-column matrices of basis function
pairs with at least one row, and `lagid` and `tailid`, basis by basis
(for `tailid`, basis by basis plus one) matrices of each combination's
position in the Stan tables, which hold the lag tables and then the tail
tables.
