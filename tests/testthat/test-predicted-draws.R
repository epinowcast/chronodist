ppc_data <- function(obs_time = as.Date("2025-01-10"), primary = "uniform") {
  return(as_epidist_chronodist_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_time = obs_time,
    pmiss_by_event = FALSE, primary = primary
  ))
}

ppc_draws <- function(data, dpars, strata = NULL) {
  n <- length(dpars[[1]])
  prep <- mock_prep(data, dpars)
  idx <- .cd_draw_index(seq_len(n), nchains = 1, niterations = n)
  return(.cd_predicted_draws(prep, data, idx, strata = strata))
}

test_that(".cd_predicted_draws() gives a row per individual, event, draw", {
  data <- ppc_data()
  data$n <- c(1, 3, 2)
  withr::local_seed(11)
  out <- ppc_draws(data, toy_dpars(n = 10))
  expect_named(out, c(
    ".row", ".individual", "pathway", "event", ".chain", ".iteration",
    ".draw", "recorded", ".prediction", "error"
  ))
  # Every row is expanded by its count, and each individual has every event
  # of their pathway in every draw.
  expect_identical(nrow(out), 6L * 10L * 4L)
  expect_length(unique(out$.individual), 6L)
  per_row <- tapply(out$.individual, out$.row, function(x) {
    return(length(unique(x)))
  })
  expect_identical(as.integer(per_row), c(1L, 3L, 2L))
  expect_s3_class(out$recorded, "Date")
  expect_s3_class(out$.prediction, "Date")
  first <- out[out$.row == 1 & out$event == "onset", ]
  expect_identical(unique(first$recorded), as.Date("2025-01-01"))
  expect_identical(sort(unique(out$.draw)), 1:10)
  expect_true(all(is.na(out$error) == is.na(out$.prediction)))
})

test_that(".cd_predicted_draws() puts the strata columns first", {
  data <- ppc_data()
  strata <- data.frame(site = c("a", "b", "a"), stringsAsFactors = FALSE)
  withr::local_seed(12)
  out <- ppc_draws(data, toy_dpars(n = 4), strata = strata)
  expect_identical(names(out)[1:3], c("site", ".row", ".individual"))
  expect_identical(out$site, strata$site[out$.row])
})

test_that("replicated dates are not after the observation time", {
  data <- ppc_data()
  ndraws <- 500
  dp <- toy_dpars(n = ndraws)
  dp$perror <- rep(0.5, ndraws)
  dp$pmiss <- rep(1e-6, ndraws)
  withr::local_seed(13)
  out <- ppc_draws(data, dp)
  expect_lte(max(out$.prediction, na.rm = TRUE), as.Date("2025-01-10"))
  # Wrong dates fall in the window from date_min to the observation time.
  wrong <- out$.prediction[!is.na(out$error) & out$error]
  expect_gte(min(wrong), attr(data, "date_min"))
  expect_gt(length(unique(wrong)), 5L)
})

test_that("replicated missingness matches pmiss in expectation", {
  # Far from the observation time every event has happened, so each is
  # recorded with probability 1 - pmiss, given at least one is recorded.
  data <- ppc_data(obs_time = as.Date("2025-06-01"))
  ndraws <- 3000
  dp <- toy_dpars(n = ndraws)
  dp$perror <- rep(1e-6, ndraws)
  dp$pmiss <- rep(0.3, ndraws)
  withr::local_seed(14)
  out <- ppc_draws(data, dp)
  expect_equal(
    mean(!is.na(out$.prediction)), 0.7 / (1 - 0.3^4),
    tolerance = 0.02
  )
})

test_that("replicated errors match perror in expectation", {
  data <- ppc_data(obs_time = as.Date("2025-06-01"))
  ndraws <- 3000
  dp <- toy_dpars(n = ndraws)
  dp$perror <- rep(0.2, ndraws)
  dp$pmiss <- rep(0.3, ndraws)
  withr::local_seed(15)
  out <- ppc_draws(data, dp)
  # Whether a recorded date is wrong does not depend on what else is
  # recorded, so the share of wrong dates is perror.
  expect_equal(mean(out$error, na.rm = TRUE), 0.2, tolerance = 0.02)
})

test_that("truncation leaves later events unrecorded", {
  data <- ppc_data()
  ndraws <- 1000
  dp <- toy_dpars(n = ndraws)
  dp$perror <- rep(1e-6, ndraws)
  dp$pmiss <- rep(1e-6, ndraws)
  withr::local_seed(16)
  # The third individual's report is on 4 January, so with the observation
  # time that day their death has often not happened.
  data$cd_tobs[3] <- data$cd_tobs[3] - 6L
  out <- ppc_draws(data, dp)
  death <- out[out$.row == 3 & out$event == "death", ]
  expect_gt(mean(is.na(death$.prediction)), 0.2)
  expect_lte(
    max(out$.prediction[out$.row == 3], na.rm = TRUE),
    as.Date("2025-01-04")
  )
})

test_that("the anchor of aggregated rows is recovered from the window", {
  for (primary in c("uniform", "expgrowth", "curve")) {
    data <- suppressMessages(ppc_data(primary = primary))
    expect_identical(.cd_row_anchor(data), data$.anchor)
    data$.anchor <- NULL
    expect_identical(
      .cd_row_anchor(data),
      as.Date(c("2025-01-01", "2025-01-02", "2025-01-03"))
    )
  }
})

test_that("chronodist_predicted_draws() expands the fitted rows", {
  data <- ppc_data()
  delays <- toy_structure()$delays
  fam <- epidist::epidist_family(data, delays_family(delays))
  form <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 1))
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(rbind(data, data), fam, form)
  )
  object <- list(data = agg, formula = form, family = fam)
  ndraws <- 5L
  local_mocked_bindings(
    .cd_prepare = function(fit, newdata, ndraws) {
      idx <- .cd_draw_index(seq_len(ndraws), nchains = 1, niterations = 5)
      return(list(
        prep = mock_prep(newdata, toy_dpars(n = ndraws)), index = idx
      ))
    }
  )
  expect_identical(names(formals(chronodist_predicted_draws))[1], "object")
  withr::local_seed(17)
  out <- chronodist_predicted_draws(object, ndraws = ndraws)
  # Six individuals in three patterns of two.
  expect_length(unique(out$.individual), 6L)
  expect_identical(nrow(out), 6L * ndraws * 4L)
  expect_setequal(
    unique(out$recorded[out$event == "onset"]),
    as.Date(c("2025-01-01", NA, "2025-01-03"))
  )
})
