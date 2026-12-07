# Extracted from test-fit.R:55

# prequel ----------------------------------------------------------------------
skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if_not_installed("loo")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

# test -------------------------------------------------------------------------
withr::local_seed(1)
delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_chronodist(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_time = as.Date("2025-02-20")
  )
data <- suppressMessages(
    as_epidist_chronodist_model(
      sim$observed, delays,
      obs_time = as.Date("2025-02-20"), max_delay = 20, primary = "uniform"
    )
  )
fit <- suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 200, refresh = 0, seed = 1
  ))
ll <- brms::log_lik(fit)
expect_identical(dim(ll), c(100L, nrow(fit$data)))
expect_true(all(is.finite(ll)))
pp <- brms::posterior_predict(fit)
expect_identical(dim(pp), dim(ll))
expect_true(all(pp >= 0 & pp <= 3))
expect_s3_class(suppressWarnings(loo::loo(fit)), "loo")
dd <- chronodist_delay_summary_draws(fit, ndraws = 10)
expect_identical(names(dd)[1:4], c(".row", ".chain", ".iteration", ".draw"))
expect_identical(nrow(dd), 2L * 10L)
expect_true(all(is.na(dd$.chain) & is.na(dd$.iteration)))
expect_setequal(dd$.draw, 1:10)
picked <- chronodist_delay_parameter_draws(fit, draw_ids = c(5, 2))
expect_identical(nrow(picked), 2L * 2L * nrow(fit$data))
expect_true(all(is.na(picked$.chain)))
expect_setequal(picked$.draw, 1:2)
mu <- brms::as_draws_matrix(fit, variable = "b_Intercept")[c(5, 2), 1]
expect_equal(
    unique(picked$mu[picked$delay == "onset to report"]),
    as.numeric(mu), tolerance = 1e-10
  )
