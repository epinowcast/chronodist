# Long draws of the parameters of an error family

The kernel scales `errorscale` and `errorsd`, and for a mixture the
weight of each family, `errortheta<family>`, as probabilities from a
softmax with the first family as reference.

## Usage

``` r
.cd_error_draws(prep, data, rows)
```

## Arguments

- prep:

  A `brmsprep` object.

- data:

  The `epidist_chronodist_model` behind it.

- rows:

  Rows of `prep` to use.

## Value

A named list of vectors in the row order of
[`.cd_long_rows()`](https://samabbott.co.uk/chronodist/reference/dot-cd_long_rows.md),
empty with uniform errors alone.
