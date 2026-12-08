skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

test_that("brms methods match the uncached methods on a real fit", {
  withr::local_seed(2)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  observed <- sim$observed
  # A continuous covariate gives every row its own delay parameters.
  observed$x <- seq(-1, 1, length.out = nrow(observed))
  data <- suppressMessages(as_epidist_chronodist_model(
    observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 20, primary = "uniform"
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1 + x), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 200, refresh = 0, seed = 1
  ))
  bare <- fit
  bare$family$cd_cache <- NULL
  nd <- fit$data[1:10, ]
  for (args in list(
    list(), list(draw_ids = c(9, 2, 30)), list(newdata = nd),
    list(newdata = nd, draw_ids = 1:15)
  )) {
    ll <- do.call(brms::log_lik, c(list(fit), args))
    expect_identical(ll, do.call(brms::log_lik, c(list(bare), args)))
    set.seed(5)
    pp <- do.call(brms::posterior_predict, c(list(fit), args))
    set.seed(5)
    expect_identical(
      pp, do.call(brms::posterior_predict, c(list(bare), args))
    )
  }
  expect_length(ls(fit$family$cd_cache, all.names = TRUE), 0L)
  # An error part way through a call leaves nothing wrong behind.
  expect_error(brms::log_lik(fit, newdata = nd[, "y", drop = FALSE]))
  expect_identical(brms::log_lik(fit), brms::log_lik(bare))
})
