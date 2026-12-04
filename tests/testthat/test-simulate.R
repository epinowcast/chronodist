test_that("simulate_chronodist() accepts per-event missingness", {
  set.seed(2)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    2000, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    prop_missing = c(onset = 0.5, report = 0, hosp = 0.1), prob_error = 0
  )
  miss <- colMeans(is.na(sim$observed[c("onset", "report", "hosp")]))
  expect_equal(miss[["onset"]], 0.5, tolerance = 0.1)
  expect_identical(miss[["report"]], 0)
  expect_equal(miss[["hosp"]], 0.1, tolerance = 0.3)
  expect_error(
    simulate_chronodist(
      10, delays,
      mean = c(3, 5), sd = c(2, 3),
      start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
      prop_missing = c(0.1, 0.2)
    )
  )
})
