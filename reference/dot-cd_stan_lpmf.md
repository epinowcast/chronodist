# The `chronodist` lpmf for a given data set

The lpmf is the Stan chunk `inst/stan/chronodist_lpmf.stan`, read with
[`.cd_stan_chunk()`](https://chronodist.epinowcast.org/reference/dot-cd_stan_chunk.md)
and its placeholders filled in for the model, as epidist does for its
model chunks. Its body, `chronodist_lpmf_impl()`, is fixed. Each delay's
daily pmf and CDF are built with `primarycensored` once per stratum of
rows sharing their distributional parameters, along with the pmf and CDF
of each pair of delays in sequence that the closed form needs. So is the
log probability of being in the line list for each pathway,
`chronodist_cond_lnorm()`, which does not depend on a row's dates or
observation time. Every row's recorded dates are passed to
`chronodist_closed_ll()` where its pathway allows, and to the grid
likelihood `chronodist_ll()` otherwise, less that log probability, and
weighted by how many individuals share them. What the closed form needs
from each row's dates is built once in R
([`.cd_row_index()`](https://chronodist.epinowcast.org/reference/dot-cd_row_index.md)),
so each row only looks it up.

## Usage

``` r
.cd_stan_lpmf(data, profile = getOption("chronodist.profile", FALSE))
```

## Arguments

- data:

  An `epidist_chronodist_model`.

- profile:

  Whether to keep the Stan
  [`profile()`](https://rdrr.io/r/stats/profile.html) statements.

## Value

Stan code as a string.

## Details

The placeholders are:

- `cd_delay_pmf_cases`, one case per delay in
  `chronodist_delay_pmf_k()`, with its `primarycensored` parameters;

- `cd_dpar_cases`, one case per distributional parameter in
  `chronodist_dpar()`;

- `cd_dpars_decl` and `cd_dpars_pack`, the distributional parameters as
  arguments and as the values passed on. They are passed as `brms`
  passes them rather than packed into one array, which would copy them
  on every call;

- `cd_dates_decl` and `cd_dates_pack`, likewise for the recorded dates;

- `cd_lq_decl` and `cd_lq_pass`, the root curve argument and the curve
  passed on, a vector of one 0 without a curve;

- `cd_root_prior_id`, the root prior: 0 flat, 1 growth, 2 a curve;

- `cd_perror_dp`, `cd_pmiss_dp` and `cd_pgrowth_dp`, the index of
  `perror`, `pmiss` and `pgrowth` among the distributional parameters, 0
  without growth;

- `cd_perror_off` and `cd_pmiss_off`, the index of each event's offset
  to `perror` and `pmiss`, 0 for an offset fixed at 0. Such an offset is
  never read, so the default model costs what a shared one does;

- `cd_mix_id`, 1 when the pathway probabilities are in the model, so
  each row mixes over its possible pathways, and 0 otherwise;

- `cd_ppath_dp`, the index of each `ppath` parameter, an empty array
  with one pathway;

- `cd_error_kind`, `cd_error_size_dp`, `cd_error_theta_dp` and
  `cd_error_reach`: each error family (1 uniform, 2 Laplace, 3 normal),
  the index of its kernel parameter and mixing weight (0 for none), and
  the reach of the kernels.

A parameter the formula fixes is passed by `brms` as one value, so it is
declared `real` and read without a row index.

With `options(chronodist.profile = TRUE)` each stage keeps its Stan
[`profile()`](https://rdrr.io/r/stats/profile.html) statement, so its
time shows in `cmdstanr`'s `$profiles()`. Otherwise each is a plain
block.
