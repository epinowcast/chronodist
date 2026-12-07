skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if_not_installed("loo")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

test_that("a fit gives log_lik, posterior predictions and loo", {
  withr::local_seed(1)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  data <- suppressMessages(
    as_epidist_chronodist_model(
      sim$observed, delays,
      obs_date = as.Date("2025-02-20"), max_delay = 20, primary = "uniform"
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
  # brms' expected values work, as for other epidist models.
  epred <- brms::posterior_epred(fit)
  expect_identical(dim(epred), dim(ll))
  expect_identical(nrow(fitted(fit)), nrow(fit$data))

  # An intercept-only fit has one stratum, so no strata columns.
  dd <- chronodist_delay_summary_draws(fit, ndraws = 10)
  expect_identical(names(dd)[1:4], c(".row", ".chain", ".iteration", ".draw"))
  expect_identical(nrow(dd), 2L * 10L)
  # A subset of draws has no chain or iteration, as in tidybayes.
  expect_true(all(is.na(dd$.chain) & is.na(dd$.iteration)))
  expect_setequal(dd$.draw, 1:10)
  # By default the parameters are drawn for the rows the model was fitted to.
  picked <- chronodist_delay_parameter_draws(fit, draw_ids = c(5, 2))
  expect_identical(nrow(picked), 2L * 2L * nrow(fit$data))
  # Draws picked by id have no chain either. As in epidist, `.draw` numbers
  # them within the subset, which brms keeps in stored order.
  expect_true(all(is.na(picked$.chain)))
  expect_setequal(picked$.draw, 1:2)
  mu <- brms::as_draws_matrix(fit, variable = "b_Intercept")[c(2, 5), 1]
  expect_equal(
    unique(picked$mu[picked$delay == "onset to report"]),
    as.numeric(mu),
    tolerance = 1e-10
  )
  expect_false("mean" %in% names(picked))
  # epidist's own summaries describe the first delay, with no family given.
  ds <- epidist::delay_summary_draws(fit)
  first <- chronodist_delay_summary_draws(fit)
  first <- first[first$delay == "onset to report", ]
  expect_s3_class(first, "chronodist_delay_draws")
  expect_identical(ds$.draw, first$.draw)
  expect_equal(ds$mean, first$mean, tolerance = 1e-10)
  # Rows from epidist_newdata() predict like the fitted rows.
  nd <- epidist::epidist_newdata(data)
  from_nd <- chronodist_prob_draws(fit, newdata = nd)
  from_fit <- chronodist_prob_draws(fit, newdata = fit$data[1, ])
  n_events <- length(attr(data, "structure")$events)
  expect_identical(nrow(from_nd), 100L * n_events)
  expect_equal(from_nd$perror, from_fit$perror, tolerance = 1e-12)
  expect_equal(from_nd$pmiss, from_fit$pmiss, tolerance = 1e-12)
  all_draws <- chronodist_prob_draws(fit)
  expect_s3_class(all_draws, "tbl_df")
  expect_identical(all_draws$.iteration, rep(1:100, n_events))
  expect_identical(
    nrow(chronodist_prob_draws(fit, ndraws = 10)), 10L * n_events
  )
  # Asking for every draw keeps the chains and iterations.
  every <- chronodist_prob_draws(fit, ndraws = 100)
  expect_identical(every$.iteration, rep(1:100, n_events))
  expect_false(anyNA(every$.chain))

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

test_that("a fit with a root curve gives dates and the curve", {
  withr::local_seed(2)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    60, delays,
    mean = c(3, 5), sd = c(2, 3), pgrowth = 0.05,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-20"),
    obs_date = as.Date("2025-02-20")
  )
  data <- suppressMessages(
    as_epidist_chronodist_model(
      sim$observed, delays,
      obs_date = as.Date("2025-02-20"), max_delay = 15, primary = "curve"
    )
  )
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, lroot ~ s(root_day, k = 5)),
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 200, refresh = 0, seed = 1
  ))
  ll <- brms::log_lik(fit)
  expect_true(all(is.finite(ll)))
  curve <- chronodist_root_draws(fit, ndraws = 10)
  expect_identical(nrow(curve), 10L * attr(data, "cd_W"))
  expect_equal(
    as.vector(tapply(curve$prior, curve$.draw, sum)), rep(1, 10),
    tolerance = 1e-8
  )
  expect_identical(min(curve$date), attr(data, "date_min"))
  dates <- chronodist_dates(fit, data, ndraws = 10)
  expect_true(all(dates$estimate <= as.Date("2025-02-20"), na.rm = TRUE))
})

test_that("a fit starts away from the mode where every date is wrong", {
  # Without default inits, one chain of this fit starts near perror = 1
  # and stays where every recorded date is wrong.
  d <- chronodist_delays(
    from = c("onset", "onset"), to = c("death", "recovery"),
    pathway = list("died", "recovered")
  )
  start <- as.Date("2025-01-01")
  sim <- withr::with_seed(404, simulate_chronodist(
    1000, d,
    mean = c(10, 15), sd = c(5, 6), start = start, end = start + 60,
    pgrowth = 0.05, pathway_probs = c(0.3, 0.7), pmiss = 0, perror = 0,
    max_delay = Inf
  ))
  ll <- sim$observed
  ll$pathway <- NA_character_
  data <- suppressMessages(as_epidist_chronodist_model(
    ll, d,
    pathway = "pathway", obs_date = Inf, id = "id"
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, ppathrecovered ~ 1),
    family = brms::lognormal(), backend = "cmdstanr", chains = 2,
    cores = 2, iter = 1000, seed = 101, refresh = 0, silent = 2
  ))
  draws <- posterior::as_draws_df(fit)
  expect_lt(max(posterior::summarise_draws(fit)$rhat, na.rm = TRUE), 1.05)
  expect_lt(stats::median(stats::plogis(draws$b_perror_Intercept)), 0.05)
})
