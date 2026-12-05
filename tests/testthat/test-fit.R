skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if_not_installed("loo")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

test_that("a fit gives log_lik, posterior predictions and loo", {
  set.seed(1)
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
      obs_time = as.Date("2025-02-20"), max_delay = 20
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

  # Imputed dates must be on or before the line list's extraction date.
  dates <- chronodist_dates(fit, data, ndraws = 20)
  obs <- as.Date("2025-02-20")
  unrec <- is.na(dates$recorded)
  expect_true(all(dates$estimate[unrec] <= obs, na.rm = TRUE))
  expect_true(all(dates$upper[unrec] <= obs, na.rm = TRUE))
  imputed <- chronodist_linelist(fit, data, m = 5)
  expect_true(all(
    as.matrix(imputed[c("onset", "report", "hosp")]) <= format(obs),
    na.rm = TRUE
  ))
})
