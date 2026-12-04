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

test_that("simulate_chronodist() keeps only those entered by obs_time", {
  set.seed(5)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  obs_time <- as.Date("2025-02-01")
  sim <- simulate_chronodist(
    500, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    prop_missing = 0.2, prob_error = 0, obs_time = obs_time, entry = "hosp"
  )
  expect_true(all(sim$true$hosp <= obs_time))
  all_sim <- simulate_chronodist(
    500, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    prop_missing = 0.2, prob_error = 0, obs_time = obs_time
  )
  expect_true(any(all_sim$true$hosp > obs_time))
  expect_error(
    simulate_chronodist(
      10, delays,
      mean = c(3, 5), sd = c(2, 3),
      start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
      entry = "death"
    ),
    "entry"
  )
})

test_that("simulate_chronodist() hides outcome branches", {
  set.seed(7)
  delays <- chronodist_delays(
    c("onset", "hosp"), c("hosp", "death"),
    pathway = list(c("alive", "dead"), "dead")
  )
  sim <- simulate_chronodist(
    200, delays,
    mean = c(3, 6), sd = c(1.5, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"),
    branches = c("dead", "alive")
  )
  expect_true(all(is.na(sim$observed$pathway)))
  expect_true(all(sim$true$pathway %in% c("alive", "dead")))
})
