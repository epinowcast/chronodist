test_that("simulate_chronodist() accepts per-event missingness", {
  withr::local_seed(2)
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
  withr::local_seed(5)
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

# Chi-squared test of simulated daily delays against the double censored,
# truncated pmf the likelihood uses.
expect_delays_match_dpcens <- function(delay, pdist, args, D, growth) {
  pcens_args <- c(
    list(
      x = 0:(D - 1), pdist = pdist, pwindow = 1, swindow = 1, L = 0, D = D
    ),
    args
  )
  if (growth != 0) {
    pcens_args$dprimary <- primarycensored::dexpgrowth
    pcens_args$primary_args <- list(r = growth)
  }
  pmf <- do.call(primarycensored::dpcens, pcens_args)
  counts <- tabulate(delay + 1, nbins = D)
  expect_identical(sum(counts), length(delay))
  test <- suppressWarnings(stats::chisq.test(counts, p = pmf / sum(pmf)))
  expect_gt(test$p.value, 0.001)
  return(invisible(test))
}

test_that("simulated delays match primarycensored's pmf", {
  withr::local_seed(58)
  delays <- chronodist_delays(c("onset", "hosp"), c("hosp", "death"))
  family <- chronodist_family("gamma", hospdeath = "lognormal")
  start <- as.Date("2025-01-01")
  end <- as.Date("2025-03-01")
  mean <- c(5, 4)
  sd <- c(3, 3)
  sdlog <- sqrt(log(1 + (sd[2] / mean[2])^2))
  for (growth in c(0, 0.2)) {
    sim <- simulate_chronodist(
      20000, delays,
      mean = mean, sd = sd, family = family, start = start, end = end,
      growth = growth,
      prop_missing = 0, prob_error = 0, obs_time = end + 200,
      max_delay = 12
    )
    tr <- sim$true
    expect_delays_match_dpcens(
      as.numeric(tr$hosp - tr$onset), stats::pgamma,
      list(shape = (mean[1] / sd[1])^2, rate = mean[1] / sd[1]^2),
      D = 12, growth = growth
    )
    expect_delays_match_dpcens(
      as.numeric(tr$death - tr$hosp), stats::plnorm,
      list(meanlog = log(mean[2]) - sdlog^2 / 2, sdlog = sdlog),
      D = 12, growth = growth
    )
  }
})

test_that("weibull and exponential delays match primarycensored's pmf", {
  withr::local_seed(7)
  shape <- 1.5
  scale <- 5 / gamma(1 + 1 / shape)
  sd <- scale * sqrt(gamma(1 + 2 / shape) - gamma(1 + 1 / shape)^2)
  expect_delays_match_dpcens(
    .cd_rdelay(20000, "weibull", 5, sd, max_delay = 15),
    stats::pweibull, list(shape = shape, scale = scale),
    D = 15, growth = 0
  )
  expect_delays_match_dpcens(
    .cd_rdelay(20000, "exponential", 3, 3, max_delay = 15, growth = 0.1),
    stats::pexp, list(rate = 1 / 3),
    D = 15, growth = 0.1
  )
  expect_error(.cd_rdelay(10, "gengamma", 3, 2), "does not simulate")
})

test_that("simulate_chronodist() can leave delays untruncated", {
  withr::local_seed(1)
  delays <- chronodist_delays("onset", "report")
  sim <- simulate_chronodist(
    2000, delays,
    mean = 10, sd = 8,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"),
    prop_missing = 0, prob_error = 0, max_delay = Inf
  )
  expect_gt(max(as.numeric(sim$true$report - sim$true$onset)), 30)
})

test_that("simulated wrong dates follow the model's error distribution", {
  withr::local_seed(11)
  delays <- chronodist_delays("onset", "report")
  start <- as.Date("2025-01-01")
  obs_time <- as.Date("2025-01-10")
  sim <- simulate_chronodist(
    4000, delays,
    mean = 3, sd = 2, start = start, end = obs_time,
    prop_missing = 0, prob_error = 1, obs_time = obs_time
  )
  obs <- as.integer(sim$observed$onset - start) + 1L
  true <- as.integer(sim$true$onset - start) + 1L
  n_days <- as.integer(obs_time - start) + 1L
  # The model draws a wrong date uniformly over every day, the true day
  # included, and flags it as an error.
  expect_true(all(sim$error$onset))
  test <- stats::chisq.test(tabulate(obs, nbins = n_days))
  expect_gt(test$p.value, 0.001)
  same <- stats::binom.test(sum(obs == true), length(obs), 1 / n_days)
  expect_gt(same$p.value, 0.001)
})
