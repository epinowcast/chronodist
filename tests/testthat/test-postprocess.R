test_that(".cd_true_summary() keeps imputed real-time dates by tobs", {
  # The unrecorded event happens by tobs = 10 in 60% of draws, but its
  # most common draw (day 11) is after tobs.
  true_ev <- cbind(
    recorded = rep(5, 10),
    unrecorded = c(rep(11, 4), 8, 8, 9, 9, 10, 10)
  )
  rt <- .cd_true_summary(true_ev, c(FALSE, TRUE), tobs = 10, real_time = TRUE)
  expect_true(all(rt$estimate[2] <= 10, rt$upper[2] <= 10))
  expect_identical(rt$estimate[1], 5)
  retro <- .cd_true_summary(
    true_ev, c(FALSE, TRUE),
    tobs = 10, real_time = FALSE, estimate = "mode"
  )
  expect_identical(retro$estimate[2], 11)
})

test_that(".cd_true_summary() gives the median by default and the mode", {
  # A right-skewed posterior: the mode is below the median.
  true_ev <- cbind(c(rep(3, 4), 4, 5, 6, 7, 8))
  med <- .cd_true_summary(true_ev, TRUE, tobs = 20, real_time = FALSE)
  mode <- .cd_true_summary(
    true_ev, TRUE,
    tobs = 20, real_time = FALSE, estimate = "mode"
  )
  expect_identical(med$estimate, 4)
  expect_identical(mode$estimate, 3)
  expect_identical(med$lower, mode$lower)
  expect_identical(med$upper, mode$upper)
})

test_that(".cd_true_summary() gives NA when an event never happens", {
  true_ev <- cbind(rep(12, 5))
  out <- .cd_true_summary(true_ev, TRUE, tobs = 10, real_time = TRUE)
  expect_true(is.na(out$estimate))
  expect_true(is.na(out$lower))
})

test_that("summarise_draws_by() summarises by group", {
  draws <- data.frame(
    .draw = rep(1:4, 2), delay = rep(c("a", "b"), each = 4),
    mean = c(1, 2, 3, 4, 10, 20, 30, 40), stringsAsFactors = FALSE
  )
  out <- summarise_draws_by(draws, vars = "mean", by = "delay")
  expect_identical(out$delay, c("a", "b"))
  expect_identical(out$estimate, c(2.5, 25))
})

test_that("summarise_draws_by() treats an empty by as one group", {
  draws <- data.frame(.draw = 1:4, perror = c(0.1, 0.2, 0.3, 0.4))
  out <- summarise_draws_by(draws, vars = "perror", by = character(0))
  expect_identical(nrow(out), 1L)
  expect_equal(out$estimate, 0.25)
  expect_named(out, c("variable", "estimate", "q2.5", "q50", "q97.5"))
})

pp_data <- function(real_time = TRUE) {
  return(as_epidist_chronodist_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_time = if (real_time) as.Date("2025-01-10")
  ))
}

test_that(".cd_draw_index() gives tidybayes chain, iteration and draw", {
  idx <- .cd_draw_index(c(2L, 5L, 6L), nchains = 2, niterations = 3)
  expect_named(idx, c(".chain", ".iteration", ".draw"))
  expect_identical(idx$.chain, c(1L, 2L, 2L))
  expect_identical(idx$.iteration, c(2L, 2L, 3L))
  expect_identical(idx$.draw, c(2L, 5L, 6L))
})

test_that(".cd_draw_index() gives NA chains when draws do not add up", {
  expect_warning(
    .cd_draw_index(1:3, nchains = 2, niterations = NA),
    "do not match"
  )
  idx <- suppressWarnings(.cd_draw_index(1:3, nchains = 2, niterations = NA))
  expect_true(all(is.na(idx$.chain)))
  expect_identical(idx$.draw, 1:3)
})

test_that(".cd_delay_draws() returns long draws with epidist summaries", {
  data <- pp_data()
  dp <- toy_dpars(n = 3)
  prep <- mock_prep(data, dp)
  idx <- .cd_draw_index(1:3, nchains = 1, niterations = 3)
  out <- .cd_delay_draws(prep, data, idx, rows = 1:2)
  expect_s3_class(out, "data.frame")
  expect_identical(nrow(out), 3L * 2L * 3L)
  expect_identical(
    names(out)[1:9],
    c(
      ".row", ".chain", ".iteration", ".draw", "delay", "from", "to",
      "pathway", "family"
    )
  )
  expect_true(all(c("mu", "sigma", "shape", "mean", "sd") %in% names(out)))
  ln <- out[out$delay == "onset to report", ]
  expect_equal(ln$mean, rep(exp(0.8 + 0.5^2 / 2), 6), tolerance = 1e-12)
  expect_true(all(is.na(ln$shape)))
  gm <- out[out$delay == "onset to hosp", ]
  expect_equal(gm$mu, rep(2, 6), tolerance = 1e-12)
  expect_equal(gm$mean, rep(2, 6), tolerance = 1e-12)
  expect_equal(gm$sd, rep(2 / sqrt(2), 6), tolerance = 1e-12)
  wb <- out[out$delay == "hosp to death", ]
  expect_equal(wb$mean, rep(2.5, 6), tolerance = 1e-12)
})

test_that(".cd_delay_draws() adds quantiles through epidist", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 2))
  idx <- .cd_draw_index(1:2, nchains = 1, niterations = 2)
  out <- .cd_delay_draws(prep, data, idx, rows = 1, probs = 0.5)
  ln <- out[out$delay == "onset to report", ]
  expect_equal(ln$q50, rep(exp(0.8), 2), tolerance = 1e-12)
})

test_that(".cd_prob_draws() returns long draws of perror and pmiss", {
  data <- pp_data()
  dp <- toy_dpars(n = 3)
  prep <- mock_prep(data, dp)
  idx <- .cd_draw_index(1:3, nchains = 1, niterations = 3)
  out <- .cd_prob_draws(prep, data, idx, rows = 1:2)
  expect_named(
    out, c(".row", ".chain", ".iteration", ".draw", "perror", "pmiss")
  )
  expect_identical(nrow(out), 6L)
  expect_equal(out$perror, rep(dp$perror, 2), tolerance = 1e-12)
  expect_equal(out$pmiss, rep(dp$pmiss, 2), tolerance = 1e-12)
})

test_that(".cd_row_draws() gives long draws of every date of every row", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 4))
  idx <- .cd_draw_index(1:4, nchains = 2, niterations = 2)
  set.seed(1)
  out <- .cd_date_rows(prep, data, function(s) {
    return(.cd_row_draws(s, idx))
  })
  expect_true(all(c(
    ".row", "id", "pathway", "event", ".chain", ".iteration", ".draw",
    "recorded", "date", "error"
  ) %in% names(out)))
  n_ev <- sum(attr(data, "structure")$active[data$cd_pathway, ])
  expect_identical(nrow(out), 4L * n_ev)
  expect_s3_class(out$date, "Date")
  expect_type(out$error, "logical")
  expect_true(all(is.na(out$error[is.na(out$recorded)])))
  expect_false(anyNA(out$error[!is.na(out$recorded)]))
  expect_identical(sort(unique(out$.chain)), 1:2)
})

test_that(".cd_row_summary() summarises the same samples as the draws", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 50))
  idx <- .cd_draw_index(1:50, nchains = 1, niterations = 50)
  tobs <- as.numeric(data$.obs_time)[1]
  expect_length(unique(data$.obs_time), 1L)
  set.seed(3)
  summ <- .cd_date_rows(prep, data, function(s) {
    return(.cd_row_summary(s, real_time = TRUE))
  })
  set.seed(3)
  draws <- .cd_date_rows(prep, data, function(s) {
    return(.cd_row_draws(s, idx))
  })
  key <- paste(draws$.row, draws$event)
  key <- factor(key, levels = unique(key))
  expect_identical(levels(key), paste(summ$.row, summ$event))
  expect_equal(
    as.vector(tapply(draws$error, key, mean)), summ$p_error,
    tolerance = 1e-12
  )
  expect_equal(
    as.vector(tapply(as.numeric(draws$date) <= tobs, key, mean)),
    summ$p_happened,
    tolerance = 1e-12
  )
})

test_that(".cd_row_summary() summarises one row's samples", {
  s <- list(
    row = 1L, id = 1L, pathway = "all", events = c("a", "b"),
    recorded = as.Date(c("2025-01-02", NA)),
    true = cbind(
      rep(as.numeric(as.Date("2025-01-02")), 4),
      as.numeric(as.Date("2025-01-02")) + c(1, 2, 2, 9)
    ),
    error = cbind(rep(FALSE, 4), rep(NA, 4)),
    tobs = as.numeric(as.Date("2025-01-05"))
  )
  out <- .cd_row_summary(s, real_time = TRUE)
  expect_identical(out$p_error, c(0, NA))
  expect_identical(out$p_happened, c(1, 0.75))
  expect_identical(out$estimate, as.Date(c("2025-01-02", "2025-01-04")))
  expect_lte(as.numeric(out$upper[2]), as.numeric(as.Date("2025-01-05")))
})

exp_gg_data <- function() {
  delays <- chronodist_delays(
    from = c("onset", "onset", "hosp"),
    to = c("report", "hosp", "death"),
    family = c("lognormal", "exponential", "gengamma"),
    name = c("a", "oh", "hd")
  )
  return(as_epidist_chronodist_model(
    toy_linelist(), delays,
    max_delay = 6L, obs_time = as.Date("2025-01-10")
  ))
}

test_that(".cd_delay_draws() summarises exponential and gengamma delays", {
  skip_if_not_installed("flexsurv")
  data <- exp_gg_data()
  dp <- list(
    mu = rep(0.8, 2), sigma = rep(0.5, 2), muoh = rep(3, 2),
    muhd = rep(1.5, 2), sigmahd = rep(0.4, 2), Qhd = rep(0.8, 2),
    perror = rep(0.1, 2), pmiss = rep(0.2, 2)
  )
  prep <- mock_prep(data, dp)
  idx <- .cd_draw_index(1:2, nchains = 1, niterations = 2)
  out <- .cd_delay_draws(prep, data, idx, rows = 1, probs = 0.5)
  ex <- out[out$delay == "onset to hosp", ]
  expect_equal(ex$mean, c(3, 3), tolerance = 1e-12)
  expect_equal(ex$sd, c(3, 3), tolerance = 1e-12)
  expect_equal(ex$q50, rep(3 * log(2), 2), tolerance = 1e-10)
  expect_true(all(is.na(ex$shape)))
  gg <- out[out$delay == "hosp to death", ]
  stacy <- .gengamma_stacy(1.5, 0.4, 0.8)
  dens <- function(x) {
    return(flexsurv::dgengamma.orig(
      x,
      shape = stacy$shape, scale = stacy$scale, k = stacy$k
    ))
  }
  m1 <- stats::integrate(function(x) x * dens(x), 0, Inf)$value
  m2 <- stats::integrate(function(x) x^2 * dens(x), 0, Inf)$value
  expect_equal(gg$mean, rep(m1, 2), tolerance = 1e-6)
  expect_equal(gg$sd, rep(sqrt(m2 - m1^2), 2), tolerance = 1e-6)
  expect_equal(gg$Q, c(0.8, 0.8), tolerance = 1e-12)
})

test_that(".cd_p_happened() is one without an observation time", {
  true_ev <- cbind(c(5, 12, 12, 8), c(11, 11, 9, 9))
  expect_identical(.cd_p_happened(true_ev, 10, real_time = TRUE), c(0.5, 0.5))
  expect_identical(.cd_p_happened(true_ev, 10, real_time = FALSE), c(1, 1))
})

mock_linelist <- function(data, n, seed) {
  idx <- .cd_draw_index(seq_len(n), nchains = 1, niterations = n)
  local_mocked_bindings(
    .cd_prepare = function(fit, newdata, ndraws) {
      return(list(prep = mock_prep(data, toy_dpars(n = n)), index = idx))
    }
  )
  set.seed(seed)
  imp <- chronodist_linelist(NULL, data, m = n)
  set.seed(seed)
  draws <- chronodist_date_draws(NULL, data, ndraws = n)
  return(list(imp = imp, draws = draws))
}

test_that("chronodist_linelist() returns imputations that differ", {
  data <- pp_data()
  out <- mock_linelist(data, n = 20, seed = 4)$imp
  expect_identical(
    names(out)[1:6],
    c(".imputation", ".chain", ".iteration", ".draw", "id", "pathway")
  )
  expect_identical(out$.imputation, rep(1:20, each = nrow(data)))
  by_imp <- split(out[c("onset", "report", "hosp", "death")], out$.imputation)
  expect_gt(length(unique(by_imp)), 1L)
})

test_that("chronodist_linelist() keeps each person's dates from one draw", {
  data <- pp_data()
  res <- mock_linelist(data, n = 20, seed = 5)
  long <- stats::reshape(
    res$imp[c(".draw", "id", "onset", "report", "hosp", "death")],
    direction = "long", idvar = c(".draw", "id"),
    varying = c("onset", "report", "hosp", "death"), v.names = "imputed",
    timevar = "event", times = c("onset", "report", "hosp", "death")
  )
  both <- merge(res$draws, long, by = c(".draw", "id", "event"))
  expect_identical(nrow(both), nrow(res$draws))
  happened <- !is.na(both$imputed)
  expect_identical(both$imputed[happened], both$date[happened])
})

test_that("chronodist_linelist() leaves events after obs_time as NA", {
  data <- pp_data()
  res <- mock_linelist(data, n = 50, seed = 6)
  later <- is.na(res$draws$recorded) &
    res$draws$date > as.Date("2025-01-10")
  expect_true(any(later))
  key <- paste(res$draws$.draw, res$draws$id)
  imp_key <- paste(res$imp$.draw, res$imp$id)
  for (e in unique(res$draws$event)) {
    sel <- res$draws$event == e
    imputed <- res$imp[[e]][match(key[sel], imp_key)]
    expect_identical(is.na(imputed), later[sel])
  }
})

test_that("chronodist_linelist() warns when m exceeds the draws", {
  data <- pp_data()
  local_mocked_bindings(
    .cd_prepare = function(fit, newdata, ndraws) {
      idx <- .cd_draw_index(1:5, nchains = 1, niterations = 5)
      return(list(prep = mock_prep(data, toy_dpars(n = 5)), index = idx))
    }
  )
  expect_warning(
    chronodist_linelist(NULL, data, m = 8), "only 5 posterior draws"
  )
  out <- suppressWarnings(chronodist_linelist(NULL, data, m = 8))
  expect_identical(max(out$.imputation), 5L)
})

test_that("chronodist_linelist() warns on a single best guess", {
  data <- pp_data()
  local_mocked_bindings(
    .cd_prepare = function(fit, newdata, ndraws) {
      idx <- .cd_draw_index(1:10, nchains = 1, niterations = 10)
      return(list(prep = mock_prep(data, toy_dpars(n = 10)), index = idx))
    }
  )
  expect_warning(
    chronodist_linelist(NULL, data, summary = "best"),
    "understates the uncertainty"
  )
  out <- suppressWarnings(chronodist_linelist(NULL, data, summary = "best"))
  expect_identical(nrow(out), nrow(data))
  expect_true("onset_status" %in% names(out))
})
