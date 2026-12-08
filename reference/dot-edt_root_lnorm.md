# Log normalising constant of the growth root prior

Log normalising constant of the growth root prior

## Usage

``` r
.edt_root_lnorm(rho, win)
```

## Arguments

- rho:

  Growth rates.

- win:

  Number of days in the window.

## Value

`log(sum(exp(-rho * (0:(win - 1)))))` for each rate.
