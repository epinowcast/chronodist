# Random individuals on the toy tree: each date recorded with probability
# 0.7, near onset and in delay order, then shuffled a little so some are
# implausible.
random_case <- function(st, D) {
  ev <- c("onset", "report", "hosp", "death")
  onset <- 0L
  hosp <- onset + sample.int(D, 1) - 1L
  true <- c(
    onset, onset + sample.int(D, 1) - 1L, hosp, hosp + sample.int(D, 1) - 1L
  )
  wrong <- stats::runif(4) < 0.2
  true[wrong] <- true[wrong] + sample(-3:3, sum(wrong), replace = TRUE)
  dates <- ifelse(stats::runif(4) < 0.7, true, NA_integer_)
  if (all(is.na(dates))) dates[sample.int(4, 1)] <- true[1]
  dates <- as.integer(dates - min(dates, na.rm = TRUE))
  tobs <- max(dates, na.rm = TRUE) + sample(0:(3 * D), 1)
  return(list(dates = dates[match(st$events, ev)], tobs = tobs))
}

random_pars <- function(D, real_time, growth, per_event, n_e) {
  pars <- toy_pars(D, real_time = real_time, growth = growth)
  pars$pmf <- lapply(pars$pmf, function(m) {
    p <- m * matrix(stats::runif(length(m), 0.5, 1.5), nrow(m))
    return(p / rowSums(p))
  })
  if (real_time && per_event) {
    pars$pmiss <- matrix(stats::runif(2 * n_e, 0.05, 0.6), 2, n_e)
  }
  return(pars)
}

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
