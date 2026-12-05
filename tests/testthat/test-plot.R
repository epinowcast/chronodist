skip_if_not_installed("ggplot2")

mock_delay_draws <- function(n = 20) {
  withr::local_seed(1)
  out <- data.frame(
    .row = 1L, .chain = 1L, .iteration = seq_len(n), .draw = seq_len(n),
    delay = rep(c("onset to report", "onset to hosp"), each = n),
    from = "onset", to = rep(c("report", "hosp"), each = n),
    pathway = rep(c("community, hospital", "hospital"), each = n),
    family = rep(c("lognormal", "gamma"), each = n),
    mu = c(stats::rnorm(n, 1, 0.05), stats::rnorm(n, 4, 0.2)),
    sigma = c(stats::rnorm(n, 0.6, 0.02), rep(NA, n)),
    shape = c(rep(NA, n), stats::rnorm(n, 4, 0.2)),
    stringsAsFactors = FALSE
  )
  return(out)
}

mock_prob_draws <- function(n = 50) {
  withr::local_seed(2)
  return(data.frame(
    .row = 1L, .chain = 1L, .iteration = seq_len(n), .draw = seq_len(n),
    perror = stats::runif(n, 0, 0.1), pmiss = stats::runif(n, 0.1, 0.3)
  ))
}

mock_dates <- function() {
  d <- as.Date("2025-01-01")
  return(data.frame(
    .row = rep(1:3, each = 2), id = rep(1:3, each = 2), pathway = "all",
    event = rep(c("onset", "report"), 3),
    recorded = d + c(0, 2, 1, 30, NA, 5),
    p_error = c(0, 0, 0, 0.99, 0, 0), p_happened = 1,
    estimate = d + c(0, 2, 1, 4, 3, 5),
    lower = d + c(0, 2, 1, 3, 2, 5), upper = d + c(0, 2, 1, 6, 4, 5),
    status = c(
      "Correct", "Correct", "Correct", "Highly likely error",
      "Imputed missing", "Correct"
    ),
    stringsAsFactors = FALSE
  ))
}

test_that("plot_chronodist_delays() draws densities per delay", {
  p <- plot_chronodist_delays(mock_delay_draws())
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_length(built$data, 2)
  expect_length(unique(built$data[[1]]$PANEL), 2L)
  expect_true(all(built$data[[2]]$y >= 0))
})

test_that("plot_chronodist_delays() overlays the true density per panel", {
  true_values <- data.frame(
    delay = c("onset to report", "onset to hosp"), mean = c(3, 4),
    sd = c(2, 2), stringsAsFactors = FALSE
  )
  p <- plot_chronodist_delays(mock_delay_draws(), true_values = true_values)
  built <- ggplot2::ggplot_build(p)
  expect_length(built$data, 3)
  expect_true(all(built$data[[3]]$linetype == "dashed"))
  expect_length(unique(built$data[[3]]$PANEL), 2L)
})

test_that("plot_chronodist_delays() errors without delay parameters", {
  expect_error(
    plot_chronodist_delays(
      data.frame(
        delay = "a", family = "lognormal", .draw = 1,
        stringsAsFactors = FALSE
      )
    ),
    "mu"
  )
})

test_that("plots take real draws from several rows of newdata", {
  data <- as_epidist_chronodist_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_time = as.Date("2025-01-10"), primary = "uniform"
  )
  dp <- toy_dpars(n = 4)
  prep <- mock_prep(data, dp)
  idx <- .cd_draw_index(1:4, nchains = 1, niterations = 4)
  draws <- .cd_delay_draws(prep, data, idx, rows = 1:2)
  true_values <- data.frame(
    delay = "onset to report", mean = 3, sd = 2, stringsAsFactors = FALSE
  )
  p <- plot_chronodist_delays(draws, true_values = true_values)
  built <- ggplot2::ggplot_build(p)
  expect_length(unique(built$data[[1]]$PANEL), 3L)
  expect_length(unique(built$data[[1]]$fill), 2L)
  expect_length(unique(built$data[[3]]$PANEL), 1L)
  skip_if_not_installed("ggdist")
  probs <- .cd_prob_draws(prep, data, idx, rows = 1:2)
  pp <- plot_chronodist_probs(probs, true_values = c(perror = 0.1))
  expect_length(unique(ggplot2::ggplot_build(pp)$data[[1]]$colour), 2L)
})

test_that("plot_chronodist_probs() shows intervals with optional truth", {
  skip_if_not_installed("ggdist")
  draws <- mock_prob_draws()
  p <- plot_chronodist_probs(draws)
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_length(built$data, 1)
  p_truth <- plot_chronodist_probs(
    draws,
    true_values = c(perror = 0.05, pmiss = 0.2)
  )
  built <- ggplot2::ggplot_build(p_truth)
  expect_length(built$data, 2)
  expect_identical(nrow(built$data[[2]]), 2L)
  expect_identical(unique(built$data[[2]]$shape), 21)
  expect_error(plot_chronodist_probs(draws[1:4]), "probabilit")
})

test_that("plot_chronodist_dates() marks errors and imputed dates", {
  dates <- mock_dates()
  p <- plot_chronodist_dates(
    dates,
    ids = 1:3, obs_time = as.Date("2025-01-11")
  )
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  # Intervals, error arrows, wrong recorded dates, dates and the
  # observation time.
  expect_length(built$data, 5)
  expect_identical(nrow(built$data[[1]]), 2L)
  expect_identical(nrow(built$data[[2]]), 1L)
  expect_identical(nrow(built$data[[4]]), 6L)
})

test_that("plot_chronodist_dates() shows likely errors by default", {
  p <- plot_chronodist_dates(mock_dates())
  expect_identical(unique(as.character(p$data$id)), "2")
  expect_message(plot_chronodist_dates(mock_dates()[-4, ]), "No likely errors")
  p_none <- suppressMessages(plot_chronodist_dates(mock_dates()[-4, ]))
  expect_length(unique(p_none$data$id), 3L)
  p_cap <- plot_chronodist_dates(mock_dates(), ids = 1:3, n = 2)
  expect_length(unique(p_cap$data$id), 2L)
})

test_that(".cd_plot_status() collapses statuses", {
  expect_identical(
    .cd_plot_status(c(
      "Correct", "Possible error", "Likely error", "Highly likely error",
      "Imputed missing", "Not yet happened"
    )),
    c(
      "Recorded", "Recorded", "Likely error", "Likely error", "Imputed",
      "Not yet happened"
    )
  )
})
