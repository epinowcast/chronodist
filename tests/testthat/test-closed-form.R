test_that("the closed form matches the grid likelihood on random cases", {
  toy <- toy_structure()
  st <- toy$st
  set.seed(37)
  for (i in 1:300) {
    D <- sample(3:7, 1)
    rt <- stats::runif(1) < 0.6
    growth <- stats::runif(1) < 0.5
    pars <- random_pars(D, rt, growth, stats::runif(1) < 0.5, 4)
    x <- random_case(st, D)
    win <- sample(c(1L, 9L, 20L), 1)
    entry <- if (rt) sample(c(0L, seq_along(st$events)), 1) else 0L
    tref <- x$tobs - sample(0:3, 1)
    up <- .cd_upward(
      x$dates, 1L, x$tobs, tref, win, pars, st, D, 20L,
      entry = entry
    )
    cf <- .cd_closed(
      x$dates, 1L, x$tobs, tref, win, pars, st, D, 20L,
      entry = entry
    )
    expect_equal(cf, up$loglik,
      tolerance = 1e-10,
      label = paste("case", i)
    )
  }
})

test_that("the closed form matches brute-force enumeration", {
  toy <- toy_structure()
  D <- 4L
  nerr <- 20L
  ev <- c("onset", "report", "hosp", "death")
  for (rt in c(TRUE, FALSE)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_pars(D, real_time = rt, growth = growth)
      if (rt) pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
      win <- if (growth) 15L else 3L
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        # Observation times past the end of the grid as well.
        for (tobs in unique(c(x$tobs, x$tobs + 9L))) {
          cf <- .cd_closed(
            dates, 1L, tobs, tobs, win, pars, toy$st, D, nerr
          )
          for (s in 1:2) {
            bf <- brute_loglik(
              dates, 1L, tobs, tobs, win, pars, toy$st, D, nerr,
              s = s
            )
            expect_equal(cf[s], bf,
              tolerance = 1e-8,
              label = paste(case, rt, growth, tobs, s)
            )
          }
        }
      }
    }
  }
})

test_that("the closed form handles entry events like brute force", {
  toy <- toy_structure()
  D <- 4L
  ev <- c("onset", "report", "hosp", "death")
  for (entry in match(c("hosp", "report", "death"), toy$st$events)) {
    pars <- toy_pars(D, growth = TRUE)
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      cf <- .cd_closed(
        dates, 1L, x$tobs, x$tobs, 9L, pars, toy$st, D, 20L,
        entry = entry
      )
      for (s in 1:2) {
        bf <- brute_loglik(
          dates, 1L, x$tobs, x$tobs, 9L, pars, toy$st, D, 20L,
          s = s, entry = entry
        )
        expect_equal(cf[s], bf,
          tolerance = 1e-8,
          label = paste(case, entry, s)
        )
      }
    }
  }
})

test_that("the closed form covers depth one trees", {
  delays <- chronodist_delays(
    from = c("onset", "onset"), to = c("report", "death")
  )
  st <- .delay_structure(delays)
  D <- 5L
  set.seed(2)
  pars <- list(
    pmf = list(
      .cd_pmf("lognormal", list(c(0.8, 1), c(0.5, 0.6)), D),
      .cd_pmf("lognormal", list(c(1.2, 1), c(0.4, 0.6)), D)
    ),
    perror = c(0.05, 0.1), pmiss = c(0.2, 0.3), pgrowth = c(0.05, -0.1)
  )
  for (dates in list(c(0L, 2L, 3L), c(NA, 2L, 3L), c(0L, NA, 9L))) {
    for (tobs in c(10L, 30L)) {
      cf <- .cd_closed(dates, 1L, tobs, tobs, 9L, pars, st, D, 20L)
      up <- .cd_upward(dates, 1L, tobs, tobs, 9L, pars, st, D, 20L)
      expect_equal(cf, up$loglik, tolerance = 1e-10)
    }
  }
})

test_that("the closed form applies to depth two trees with path nodes", {
  expect_true(.cd_closed_ok(1L, toy_structure()$st))
  branching <- chronodist_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "report")
  )
  expect_false(.cd_closed_ok(1L, .delay_structure(branching)))
  deep <- chronodist_delays(
    from = c("onset", "hosp", "icu"), to = c("hosp", "icu", "death")
  )
  expect_false(.cd_closed_ok(1L, .delay_structure(deep)))
})

test_that("a distant obs_time gives the no-obs_time likelihood times pmiss", {
  # Rows far before obs_time have every truncation term equal to one, so
  # they differ from obs_time = NULL only by the missingness terms and the
  # conditioning on a recorded date.
  toy <- toy_structure()
  st <- toy$st
  D <- 5L
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA, "2025-01-03", "2025-01-02")),
    report = as.Date(c("2025-01-04", "2025-01-06", NA, "2025-01-09")),
    hosp = as.Date(c("2025-01-03", NA, "2025-01-04", "2025-01-03")),
    death = as.Date(c(NA, NA, "2025-01-08", "2025-01-05"))
  )
  far <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-12-01"), max_delay = D
  )
  none <- as_epidist_chronodist_model(ll, toy$delays, max_delay = D)
  expect_identical(far$cd_tobs, none$cd_tobs)
  rt <- toy_pars(D)
  retro <- toy_pars(D, real_time = FALSE)
  dcols <- paste0("cd_d", seq_along(st$events))
  for (i in seq_len(nrow(far))) {
    dates <- unlist(far[i, dcols], use.names = FALSE)
    dates[dates == .missing_date] <- NA
    tobs <- far$cd_tobs[i]
    obs <- !is.na(dates)
    pfac <- sum(obs) * log(1 - rt$pmiss) + sum(!obs) * log(rt$pmiss)
    up_rt <- .cd_upward(dates, 1L, tobs, 0L, 10L, rt, st, D, 30L)
    up_retro <- .cd_upward(dates, 1L, tobs, 0L, 10L, retro, st, D, 30L)
    expect_equal(
      up_rt$loglik + up_rt$lnorm - pfac, up_retro$loglik,
      tolerance = 1e-12, label = paste("row", i)
    )
    expect_equal(
      .cd_closed(dates, 1L, tobs, 0L, 10L, rt, st, D, 30L), up_rt$loglik,
      tolerance = 1e-10
    )
    # Only days near the recorded dates are summed one by one. The rest are
    # constant runs, as without obs_time.
    lo <- min(dates[obs]) - st$depth[1] * D
    hi <- max(dates[obs]) + st$depth[1] * D
    span_rt <- .cd_closed_days(
      lo, min(tobs, hi), min(dates[obs]), max(dates[obs]), tobs,
      st$depth[1], D, TRUE
    )
    span_retro <- .cd_closed_days(
      lo, hi, min(dates[obs]), max(dates[obs]), 1000000000L,
      st$depth[1], D, FALSE
    )
    expect_identical(span_rt, span_retro, label = paste("row", i))
  }
})
