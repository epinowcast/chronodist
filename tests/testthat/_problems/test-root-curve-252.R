# Extracted from test-root-curve.R:252

# prequel ----------------------------------------------------------------------
curve_data <- function(...) {
  toy <- toy_structure()
  return(suppressMessages(as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    obs_time = as.Date("2025-01-10"), max_delay = 5,
    ...
  )))
}

# test -------------------------------------------------------------------------
days <- seq(as.Date("2024-12-30"), as.Date("2025-01-12"), by = "day")
inc <- data.frame(date = days, incidence = exp(0.1 * seq_along(days)))
data <- curve_data(root_curve = inc, date_min = as.Date("2025-01-01"))
expect_identical(attr(data, "primary"), "curve")
lq <- attr(data, "root_lq")
expect_length(lq, 10L)
expect_equal(sum(exp(lq)), 1, tolerance = 1e-12)
expect_equal(diff(lq), rep(0.1, 9), tolerance = 1e-12)
expect_null(data$root_day)
expect_false("lroot" %in% .cd_dpar_spec(data)$dpars)
sdata <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_standata
  )
expect_identical(sdata$N, 3L)
expect_equal(as.numeric(sdata$cd_lq), lq, tolerance = 1e-12)
start <- as.Date("2025-01-01")
expect_error(
    curve_data(root_curve = inc[-5, ], date_min = start), "every day"
  )
inc$incidence[3] <- 0
expect_error(curve_data(root_curve = inc, date_min = start), "positive")
expect_error(curve_data(primary = inc, date_min = start), "primary")
