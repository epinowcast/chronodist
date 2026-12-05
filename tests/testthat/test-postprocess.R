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
    tobs = 10, real_time = FALSE
  )
  expect_identical(retro$estimate[2], 11)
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
    max_delay = 6L, type = if (real_time) "real_time" else "retrospective",
    obs_time = as.Date("2025-01-10")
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
  idx <- .cd_draw_index(1:3, nchains = 2, niterations = NA)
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

test_that(".cd_date_draws() samples every date of every row", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 4))
  idx <- .cd_draw_index(1:4, nchains = 2, niterations = 2)
  set.seed(1)
  out <- .cd_date_draws(prep, data, idx)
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

test_that(".cd_summarise_dates() summarises date draws per event", {
  draws <- data.frame(
    .row = 1L, id = 1L, pathway = "all", event = rep(c("a", "b"), each = 4),
    .draw = rep(1:4, 2),
    recorded = as.Date(c(rep("2025-01-02", 4), rep(NA, 4))),
    date = as.Date("2025-01-02") + c(0, 0, 0, 0, 1, 2, 2, 9),
    error = rep(c(FALSE, NA), each = 4), stringsAsFactors = FALSE
  )
  out <- .cd_summarise_dates(
    draws,
    obs_time = as.Date("2025-01-05"), real_time = TRUE
  )
  expect_identical(out$p_error, c(0, NA))
  expect_identical(out$p_happened, c(1, 0.75))
  expect_identical(out$estimate, as.Date(c("2025-01-02", "2025-01-04")))
  expect_lte(as.numeric(out$upper[2]), as.numeric(as.Date("2025-01-05")))
})
