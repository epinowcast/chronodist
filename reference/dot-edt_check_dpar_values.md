# Check the values of one delay's parameters

Each value is one finite number. A parameter with the identity link can
be any number. A parameter with any other link, such as log or softplus,
is above zero, since the link exists to keep it there.

## Usage

``` r
.edt_check_dpar_values(d, family, delay)
```

## Arguments

- d:

  Named list of parameter values.

- family:

  The delay's `brms` or `epidist` family.

- delay:

  Delay name, for errors.

## Value

`d`, invisibly.
