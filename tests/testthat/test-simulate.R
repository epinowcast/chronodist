test_that("simulate_chronodist() accepts per-event missingness", {
  withr::local_seed(2)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    2000, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = c(onset = 0.5, report = 0, hosp = 0.1), perror = 0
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
      pmiss = c(0.1, 0.2)
    )
  )
})

test_that("simulate_chronodist() keeps only those entered by obs_date", {
  withr::local_seed(5)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  obs_date <- as.Date("2025-02-01")
  sim <- simulate_chronodist(
    500, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0.2, perror = 0, obs_date = obs_date, entry = "hosp"
  )
  expect_true(all(sim$true$hosp <= obs_date))
  all_sim <- simulate_chronodist(
    500, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0.2, perror = 0, obs_date = obs_date
  )
  expect_true(any(all_sim$true$hosp > obs_date))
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
      pgrowth = growth,
      pmiss = 0, perror = 0, obs_date = end + 200,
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
    .cd_rdelay(20000, "exponential", 3, 3, max_delay = 15, pgrowth = 0.1),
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
    pmiss = 0, perror = 0, max_delay = Inf
  )
  expect_gt(max(as.numeric(sim$true$report - sim$true$onset)), 30)
})

test_that("simulated wrong dates follow the model's error distribution", {
  withr::local_seed(11)
  delays <- chronodist_delays("onset", "report")
  start <- as.Date("2025-01-01")
  obs_date <- as.Date("2025-01-10")
  sim <- simulate_chronodist(
    4000, delays,
    mean = 3, sd = 2, start = start, end = obs_date,
    pmiss = 0, perror = 1, obs_date = obs_date
  )
  obs <- as.integer(sim$observed$onset - start) + 1L
  true <- as.integer(sim$true$onset - start) + 1L
  n_days <- as.integer(obs_date - start) + 1L
  # The model draws a wrong date uniformly over every day, the true day
  # included, and flags it as an error.
  expect_true(all(sim$error$onset))
  test <- stats::chisq.test(tabulate(obs, nbins = n_days))
  expect_gt(test$p.value, 0.001)
  same <- stats::binom.test(sum(obs == true), length(obs), 1 / n_days)
  expect_gt(same$p.value, 0.001)
})

test_that("simulated kernel errors fall near the true date", {
  withr::local_seed(12)
  delays <- chronodist_delays("onset", "report")
  start <- as.Date("2025-01-01")
  obs_date <- as.Date("2025-03-01")
  sim <- simulate_chronodist(
    4000, delays,
    mean = 3, sd = 2, start = start, end = obs_date,
    pmiss = 0, perror = 1, error = "laplace", errorscale = 2,
    obs_date = obs_date, max_delay = 10
  )
  shift <- as.integer(sim$observed$onset - sim$true$onset)
  expect_true(all(sim$error$onset))
  # The reach is 14 days, as in the model.
  expect_true(all(abs(shift) >= 1 & abs(shift) <= 14))
  # Away from the ends of the window the shifts follow the kernel.
  true <- as.integer(sim$true$onset - start)
  inside <- true >= 14 & true <= as.integer(obs_date - start) - 14
  k <- abs(shift[inside])
  p <- exp(-(1:14) / 2)
  test <- stats::chisq.test(tabulate(k, nbins = 14), p = p / sum(p))
  expect_gt(test$p.value, 0.001)
})

test_that("simulated error mixtures take their weights", {
  withr::local_seed(13)
  delays <- chronodist_delays("onset", "report")
  start <- as.Date("2025-01-01")
  obs_date <- as.Date("2025-06-01")
  sim <- simulate_chronodist(
    4000, delays,
    mean = 3, sd = 2, start = start, end = obs_date,
    pmiss = 0, perror = 1, error = c("uniform", "normal"),
    errorsd = 1, errortheta = c(0.4, 0.6), obs_date = obs_date
  )
  shift <- abs(as.integer(sim$observed$onset - sim$true$onset))
  # Normal errors move a date by at most 10 days, and few uniform errors over
  # 152 days fall that close.
  far <- mean(shift > 10)
  expect_equal(far, 0.4 * (1 - 21 / 152), tolerance = 0.05)
  expect_error(
    simulate_chronodist(
      10, delays,
      mean = 3, sd = 2, start = start, end = obs_date,
      error = c("uniform", "normal"), errortheta = c(0.5, 0.6)
    ),
    "errortheta"
  )
})

test_that("simulate_chronodist() with obs_date = Inf records every event", {
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  withr::local_seed(4)
  sim <- simulate_chronodist(
    300, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0, perror = 0.2, obs_date = Inf
  )
  # Every individual is kept, and every event happens.
  expect_identical(nrow(sim$observed), 300L)
  expect_false(anyNA(sim$observed[c("onset", "report", "hosp")]))
  # Wrong dates fall within the range of the simulated true dates.
  true_range <- range(unlist(sim$true[c("onset", "report", "hosp")]))
  wrong <- unlist(sim$observed[c("onset", "report", "hosp")])[
    unlist(sim$error[c("onset", "report", "hosp")])
  ]
  expect_gt(length(wrong), 0L)
  expect_true(all(wrong >= as.numeric(as.Date("2025-01-01"))))
  expect_true(all(wrong <= true_range[2]))
})
