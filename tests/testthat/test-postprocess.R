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

test_that(".cd_p_happened() is one without an observation time", {
  true_ev <- cbind(c(5, 12, 12, 8), c(11, 11, 9, 9))
  expect_identical(.cd_p_happened(true_ev, 10, real_time = TRUE), c(0.5, 0.5))
  expect_identical(.cd_p_happened(true_ev, 10, real_time = FALSE), c(1, 1))
})
