# A line list with one report 80 days after onset, against a maximum delay
# of 5 days. Even with both dates wrong, each within the default Laplace
# reach of 27 days of its true date, the two are at most 58 days apart.
far_report <- function() {
  onset <- as.Date("2025-01-01") + 0:19
  report <- onset + 2
  report[20] <- onset[20] + 80
  return(data.frame(onset = onset, report = report))
}

far_stancode <- function(error, prior = NULL) {
  delays <- epidisttree_delays("onset", "report")
  model_data <- suppressMessages(suppressWarnings(as_epidist_tree_model(
    far_report(), delays,
    max_delay = 5, primary = "uniform",
    obs_date = as.Date("2025-04-15")
  )))
  return(suppressMessages(epidist::epidist(
    model_data,
    family = epidisttree_family(error = error), prior = prior,
    formula = brms::bf(mu ~ 1), fn = brms::make_stancode
  )))
}

test_that("a kernel that cannot reach a far wrong date stops before fitting", {
  expect_error(far_stancode("laplace"), "1 individual")
  expect_error(far_stancode("laplace"), "27 days")
  expect_error(far_stancode("laplace"), "scale")
  expect_error(far_stancode("laplace"), "uniform")
  expect_error(far_stancode("normal"), "errorsd")
})

test_that("a uniform mixture or a wider scale prior can explain it", {
  expect_no_error(far_stancode(c("uniform", "laplace")))
  wide <- brms::prior(
    normal(log(15), 0.5),
    class = "Intercept", dpar = "errorscale"
  )
  expect_no_error(suppressWarnings(far_stancode("laplace", wide)))
  # Rows every recorded date can explain pass with the kernel alone.
  delays <- epidisttree_delays("onset", "report")
  ok <- far_report()
  ok$report[20] <- ok$onset[20] + 3
  model_data <- suppressMessages(as_epidist_tree_model(
    ok, delays,
    max_delay = 5, primary = "uniform", obs_date = as.Date("2025-04-15")
  ))
  expect_no_error(suppressMessages(epidist::epidist(
    model_data,
    family = epidisttree_family(error = "laplace"),
    formula = brms::bf(mu ~ 1), fn = brms::make_stancode
  )))
})
