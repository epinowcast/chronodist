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
