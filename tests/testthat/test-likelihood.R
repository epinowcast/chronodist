test_that("the R likelihood matches brute-force enumeration", {
  toy <- toy_structure()
  D <- 5L
  nerr <- 20L
  for (rt in c(TRUE, FALSE)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_pars(D, real_time = rt, growth = growth)
      win <- if (growth) 15L else 1L
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[
          match(toy$st$events, c("onset", "report", "hosp", "death"))
        ]
        up <- .cd_upward(
          dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D, nerr
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D, nerr,
            s = s
          )
          expect_equal(up$loglik[s], bf,
            tolerance = 1e-8,
            label = paste(case, rt, growth, s)
          )
        }
      }
    }
  }
})

test_that("an implausible date is flagged as an error", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D, n = 1)
  pars$perror <- 0.05
  set.seed(1)
  pars <- lapply(pars, function(p) {
    if (is.list(p)) {
      return(lapply(p, function(m) {
        return(m[rep(1, 400), ])
      }))
    }
    return(rep(p, 400))
  })
  x <- toy_cases()$implausible
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  up <- .cd_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, 20L)
  smp <- .cd_sample(dates, 1L, pars, toy$st, D, 20L, up)
  p_err <- colMeans(smp$error)
  names(p_err) <- toy$st$events
  expect_gt(p_err[["report"]], 0.9)
  expect_lt(p_err[["onset"]], 0.2)
  # sampled true dates respect the delays
  lag <- smp$true[, 3] - smp$true[, 1]
  expect_true(all(lag >= 0 & lag < D))
})

test_that("per-event missingness matches brute-force enumeration", {
  toy <- toy_structure()
  D <- 5L
  nerr <- 20L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    up <- chronodist:::.cd_upward(
      dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, nerr
    )
    for (s in 1:2) {
      bf <- brute_loglik(
        dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, nerr, s = s
      )
      expect_equal(up$loglik[s], bf, tolerance = 1e-8,
        label = paste(case, s)
      )
    }
  }
})

test_that("shared missingness equals equal per-event missingness", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D)
  x <- toy_cases()$hosp_missing
  ev <- c("onset", "report", "hosp", "death")
  dates <- x$dates[match(toy$st$events, ev)]
  up <- chronodist:::.cd_upward(
    dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, 20L
  )
  pars$pmiss <- matrix(pars$pmiss, 2, 4)
  up2 <- chronodist:::.cd_upward(
    dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, 20L
  )
  expect_equal(up2$loglik, up$loglik)
})

test_that("the likelihood recovers per-event missingness", {
  set.seed(3)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    300, delays, mean = c(3, 4), sd = c(1.5, 2),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-15"),
    prop_missing = c(onset = 0.4, report = 0.05, hosp = 0.2),
    prob_error = 0.02, obs_time = as.Date("2025-02-10")
  )
  d <- as_epidist_chronodist_model(
    sim$observed, delays, obs_time = as.Date("2025-02-10"), max_delay = 12
  )
  st <- attr(d, "structure")
  D <- 12L
  true_pmf <- list(
    chronodist:::.cd_pmf(
      "lognormal", list(log(3) - log(1 + 0.25) / 2, sqrt(log(1 + 0.25))), D
    ),
    chronodist:::.cd_pmf(
      "lognormal", list(log(4) - log(1 + 0.25) / 2, sqrt(log(1 + 0.25))), D
    )
  )
  cols <- paste0("cd_d", seq_along(st$events))
  total_ll <- function(onset_miss) {
    pars <- list(
      pmf = true_pmf, perror = 0.02,
      pmiss = matrix(c(onset_miss, 0.05, 0.2), 1)
    )
    sum(vapply(seq_len(nrow(d)), function(i) {
      dates <- unlist(d[i, cols], use.names = FALSE)
      dates[dates == -100000L] <- NA
      chronodist:::.cd_upward(
        dates, d$cd_pathway[i], d$cd_tobs[i], 0L, 1L, pars, st, D,
        attr(d, "n_err_days")
      )$loglik
    }, numeric(1)))
  }
  grid <- c(0.1, 0.25, 0.4, 0.55, 0.7)
  ll <- vapply(grid, total_ll, numeric(1))
  expect_identical(grid[which.max(ll)], 0.4)
})
