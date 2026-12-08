# Pointwise log-likelihood and posterior predictions of a `chronodist` fit

The `log_lik` and `posterior_predict` methods of the `chronodist` custom
family, used by
[`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
[`loo::loo()`](https://mc-stan.org/loo/reference/loo.html),
[`brms::posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
and
[`brms::pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html).

## Usage

``` r
.cd_log_lik(i, prep, ...)

.cd_posterior_predict(i, prep, ...)
```

## Arguments

- i:

  Row of the fitted data.

- prep:

  A `brmsprep` object.

- ...:

  Unused.

## Value

A vector with one value per draw.

## Details

Rows of the fitted data are unique patterns of recorded dates and
covariates, and `n` is the number of individuals sharing each pattern.
As in `epidist`, the log-likelihood of a row is that of one individual
times `n`, so the row log-likelihoods sum to the log-likelihood the
model is fitted to. `loo` then leaves out one pattern at a time, which
is the same as leaving out one individual only when every `n` is one.
The log-likelihood of one individual uses
[`.cd_upward()`](https://chronodist.epinowcast.org/reference/dot-cd_upward.md),
the R version of the Stan likelihood.

The response of the model is the number of dates recorded for an
individual, so `posterior_predict` replicates it for one individual of
each pattern. A row with more than one possible pathway takes a pathway
for each draw from its posterior, as in
[`chronodist_date_draws()`](https://chronodist.epinowcast.org/reference/chronodist_date_draws.md),
and its log-likelihood is the mixture over its possible pathways (see
[`.cd_mix_loglik()`](https://chronodist.epinowcast.org/reference/dot-cd_mix_loglik.md)).
For each draw the true date of the root event is drawn from its
posterior given the recorded dates. The later true dates are then
simulated forward from the delays, as in
[`simulate_chronodist()`](https://chronodist.epinowcast.org/reference/simulate_chronodist.md).
An event is recorded if it has happened by the observation time and is
not missing, which has probability `1 - pmiss`, or as in
[`chronodist_predicted_draws()`](https://chronodist.epinowcast.org/reference/chronodist_predicted_draws.md)
when `pmiss` is fixed without censoring. As the likelihood is
conditioned on at least one recorded date, so are the replicates.
