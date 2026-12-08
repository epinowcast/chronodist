fam <- structure(list(), class = c("chronodist_family", "customfamily"))

test_that("rows with no individuals are left out", {
  # Window rows and other pathway rows both have n = 0.
  data <- data.frame(n = c(2, 0, 1, 0, 0), root_day = 1:5)
  expect_identical(epidist::epidist_excluded_rows(fam, data), c(2L, 4L, 5L))
  expect_identical(
    epidist::epidist_excluded_rows(fam, data.frame(n = c(1, 3))), integer(0)
  )
})

test_that("data without n leave out no rows", {
  expect_identical(
    epidist::epidist_excluded_rows(fam, data.frame(x = 1:3)), integer(0)
  )
})

curve_data <- function() {
  withr::local_seed(2)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    30, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"),
    obs_date = as.Date("2025-01-25")
  )
  return(suppressMessages(as_epidist_chronodist_model(
    sim$observed, delays,
    obs_date = as.Date("2025-01-25"), max_delay = 15
  )))
}

test_that("rows from epidist_newdata() are kept", {
  nd <- epidist::epidist_newdata(curve_data())
  expect_identical(nd$n, 1)
  expect_identical(epidist::epidist_excluded_rows(fam, nd), integer(0))
})

test_that("a default root-curve model leaves out exactly its window rows", {
  data <- curve_data()
  formula <- brms::bf(mu ~ 1)
  family <- epidist::epidist_family(data, family = brms::lognormal())
  formula <- epidist::epidist_formula(data, family, formula)
  tdata <- suppressMessages(
    epidist::epidist_transform_data_model(data, family, formula)
  )
  excluded <- epidist::epidist_excluded_rows(family, tdata)
  # One curve, so one row per day of the root window.
  expect_length(excluded, attr(data, "cd_W"))
  expect_true(all(tdata$n[-excluded] > 0))
})
