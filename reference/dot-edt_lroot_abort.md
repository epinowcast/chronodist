# Stop when the root curve's `brms` code is not in a known form

The curve's predictor is read from the Stan code `brms` writes (see
[`.edt_lroot_code()`](https://epidisttree.epinowcast.org/reference/dot-edt_lroot_code.md)),
so a `brms` release that writes it another way stops here, naming the
version, rather than giving a wrong curve.

## Usage

``` r
.edt_lroot_abort(detail, envir = parent.frame())
```

## Arguments

- detail:

  Named lines for
  [`cli::cli_abort()`](https://cli.r-lib.org/reference/cli_abort.html)
  on what was found.

- envir:

  The environment `detail` is evaluated in.
