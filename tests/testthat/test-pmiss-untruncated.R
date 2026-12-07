# Without truncation the missingness probability does not inform the delays,
# the error probability or the true dates, so it is fixed unless the formula
# names it.

untruncated_data <- function(obs_time = Inf) {
  return(suppressMessages(as_epidist_chronodist_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_time = obs_time, primary = "uniform"
  )))
}

pmiss_prep <- function(data, formula) {
  fam <- epidist::epidist_family(data, brms::lognormal())
  f <- epidist::epidist_formula(data, fam, formula)
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, f)
  )
  return(list(
    formula = f, data = agg,
    prior = epidist::epidist_prior(agg, fam, f, NULL)
  ))
}

test_that("pmiss is fixed when no row is truncated", {
  out <- pmiss_prep(untruncated_data(), mu ~ 1)
  expect_identical(out$formula$pfix$pmiss, 0.5)
  expect_false("pmiss" %in% out$prior$dpar)
  expect_identical(attr(out$data, "cd_fixed")$pmiss, 0.5)
  # Rows far enough before their observation time are not truncated either.
  far <- pmiss_prep(untruncated_data(as.Date("2026-01-01")), mu ~ 1)
  expect_identical(far$formula$pfix$pmiss, 0.5)
})

test_that("pmiss is estimated when a row is truncated", {
  out <- pmiss_prep(untruncated_data(as.Date("2025-01-07")), mu ~ 1)
  expect_null(out$formula$pfix$pmiss)
  expect_true("pmiss" %in% out$prior$dpar)
})

test_that("a formula frees pmiss without truncation", {
  data <- untruncated_data()
  out <- pmiss_prep(data, brms::bf(mu ~ 1, pmiss ~ 1))
  expect_null(out$formula$pfix$pmiss)
  expect_true("pmiss" %in% out$prior$dpar)
  # An offset alone moves one event from the fixed shared value.
  off <- pmiss_prep(data, brms::bf(mu ~ 1, pmissdeath ~ 1))
  expect_identical(off$formula$pfix$pmiss, 0.5)
  expect_null(off$formula$pfix$pmissdeath)
})

test_that("without truncation pmiss only scales the likelihood", {
  data <- untruncated_data()
  st <- attr(data, "structure")
  D <- max(attr(data, "max_delay"))
  dates <- as.integer(unlist(data[1, paste0("cd_d", seq_along(st$events))]))
  dates[dates == .cd_missing_date] <- NA
  ll <- function(mu, pmiss) {
    dp <- toy_dpars(n = 1)
    pars <- list(
      pmf = list(
        .cd_pmf("lognormal", list(mu, dp$sigma), D),
        .cd_pmf("gamma", list(dp$muoh, dp$shapeoh), D),
        .cd_pmf("weibull", list(dp$muhd, dp$shapehd), D)
      ),
      perror = dp$perror, pmiss = pmiss
    )
    return(.cd_upward(
      dates, data$cd_pathway[1], data$cd_tobs[1], data$cd_tref[1],
      data$cd_win[1], pars, st, D
    )$loglik)
  }
  expect_equal(
    ll(0.8, 0.2) - ll(0.8, 0.6), ll(1.4, 0.2) - ll(1.4, 0.6),
    tolerance = 1e-10
  )
  expect_false(isTRUE(all.equal(ll(0.8, 0.2), ll(1.4, 0.2))))
})

test_that("draws and replicates leave out a pmiss the model fixes", {
  data <- untruncated_data()
  dp <- toy_dpars(n = 200)
  dp$perror <- rep(1e-6, 200)
  dp$pmiss <- NULL
  prep <- mock_prep(data, dp)
  draws <- .cd_prob_draws(prep, data, toy_index(200), rows = 1:2)
  expect_false("pmiss" %in% names(draws))
  expect_true("perror" %in% names(draws))
  # Each replicate keeps the recorded events of its row.
  withr::local_seed(5)
  st <- attr(data, "structure")
  dcols <- paste0("cd_d", seq_along(st$events))
  for (i in seq_len(nrow(data))) {
    recorded <- sum(unlist(data[i, dcols]) != .cd_missing_date)
    yrep <- prep$family$posterior_predict(i, prep)
    expect_true(all(yrep == recorded))
  }
  # A freed pmiss is reported and replicated as before.
  dp$pmiss <- rep(0.3, 200)
  prep <- mock_prep(data, dp)
  draws <- .cd_prob_draws(prep, data, toy_index(200), rows = 1:2)
  expect_true("pmiss" %in% names(draws))
})
