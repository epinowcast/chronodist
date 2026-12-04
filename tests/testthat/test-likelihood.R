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
    up <- .cd_upward(
      dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, nerr
    )
    for (s in 1:2) {
      bf <- brute_loglik(
        dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, nerr,
        s = s
      )
      expect_equal(up$loglik[s], bf,
        tolerance = 1e-8,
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
  up <- .cd_upward(
    dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, 20L
  )
  pars$pmiss <- matrix(pars$pmiss, 2, 4)
  up2 <- .cd_upward(
    dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, 20L
  )
  expect_equal(up2$loglik, up$loglik, tolerance = 1e-12)
})

test_that("the likelihood recovers per-event missingness", {
  set.seed(3)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    300, delays,
    mean = c(3, 4), sd = c(1.5, 2),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-15"),
    prop_missing = c(onset = 0.4, report = 0.05, hosp = 0.2),
    prob_error = 0.02, obs_time = as.Date("2025-02-10")
  )
  d <- as_epidist_chronodist_model(
    sim$observed, delays,
    obs_time = as.Date("2025-02-10"), max_delay = 12
  )
  st <- attr(d, "structure")
  D <- 12L
  true_pmf <- list(
    .cd_pmf(
      "lognormal", list(log(3) - log(1 + 0.25) / 2, sqrt(log(1 + 0.25))), D
    ),
    .cd_pmf(
      "lognormal", list(log(4) - log(1 + 0.25) / 2, sqrt(log(1 + 0.25))), D
    )
  )
  cols <- paste0("cd_d", seq_along(st$events))
  total_ll <- function(onset_miss) {
    pars <- list(
      pmf = true_pmf, perror = 0.02,
      pmiss = matrix(c(onset_miss, 0.05, 0.2), 1)
    )
    return(sum(vapply(seq_len(nrow(d)), function(i) {
      dates <- unlist(d[i, cols], use.names = FALSE)
      dates[dates == -100000L] <- NA
      return(.cd_upward(
        dates, d$cd_pathway[i], d$cd_tobs[i], 0L, 1L, pars, st, D,
        attr(d, "n_err_days")
      )$loglik)
    }, numeric(1))))
  }
  grid <- c(0.1, 0.25, 0.4, 0.55, 0.7)
  ll <- vapply(grid, total_ll, numeric(1))
  expect_identical(grid[which.max(ll)], 0.4)
})

test_that("entry normalisation matches brute-force enumeration", {
  toy <- toy_structure()
  D <- 4L
  nerr <- 20L
  ev <- c("onset", "report", "hosp", "death")
  # hosp is an inner node, report a leaf
  for (entry in match(c("hosp", "report"), toy$st$events)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_pars(D, growth = growth)
      win <- 9L
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        up <- .cd_upward(
          dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D, nerr,
          entry = entry
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D, nerr,
            s = s,
            entry = entry
          )
          expect_equal(up$loglik[s], bf,
            tolerance = 1e-8,
            label = paste(case, entry, growth, s)
          )
        }
      }
    }
  }
})

test_that("an entry event at the root changes nothing", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D, growth = TRUE)
  x <- toy_cases()$hosp_missing
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  root <- toy$st$order[1, 1]
  up <- .cd_upward(
    dates, 1L, x$tobs, x$tobs, 9L, pars, toy$st, D, 20L
  )
  up_root <- .cd_upward(
    dates, 1L, x$tobs, x$tobs, 9L, pars, toy$st, D, 20L,
    entry = root
  )
  expect_equal(up_root$loglik, up$loglik, tolerance = 1e-12)
})

test_that("entry normalisation recovers a delay from a hospital line list", {
  set.seed(4)
  delays <- chronodist_delays("onset", "hosp")
  start <- as.Date("2025-01-01")
  obs_time <- as.Date("2025-02-15")
  sim <- simulate_chronodist(
    3000, delays,
    mean = 6, sd = 3, start = start,
    end = obs_time, growth = 0.1, prop_missing = 0, prob_error = 0,
    obs_time = obs_time, entry = "hosp"
  )
  obs <- sim$observed[sample.int(nrow(sim$observed), 150), ]
  d <- as_epidist_chronodist_model(
    obs, delays,
    obs_time = obs_time, date_min = start, max_delay = 20,
    primary = "expgrowth", entry = "hosp"
  )
  st <- attr(d, "structure")
  D <- 20L
  cv2 <- (3 / 6)^2
  total_ll <- function(mean, entry) {
    pmf <- .cd_pmf(
      "lognormal", list(log(mean) - log(1 + cv2) / 2, sqrt(log(1 + cv2))), D,
      pgrowth = 0.1
    )
    pars <- list(pmf = list(pmf), perror = 1e-6, pmiss = 1e-6, pgrowth = 0.1)
    return(sum(vapply(seq_len(nrow(d)), function(i) {
      return(.cd_upward(
        c(d$cd_d1[i], d$cd_d2[i]), 1L, d$cd_tobs[i], d$cd_tref[i],
        d$cd_win[i], pars, st, D, attr(d, "n_err_days"),
        entry = entry
      )$loglik)
    }, numeric(1))))
  }
  grid <- c(4, 5, 6, 7, 8)
  with_entry <- vapply(grid, total_ll, numeric(1), entry = 2L)
  without <- vapply(grid, total_ll, numeric(1), entry = 0L)
  expect_identical(grid[which.max(with_entry)], 6)
  expect_lt(grid[which.max(without)], 6)
})

test_that("latent outcome pathways match brute-force enumeration", {
  toy <- toy_branch_structure()
  st <- toy$st
  # dead first, so prob is the probability of dying
  bg <- match(c("dead", "alive"), st$pathways)
  D <- 4L
  nerr <- 20L
  win <- 9L
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D)
  pars$prob <- c(0.3, 0.6)
  cases <- toy_cases()
  for (entry in c(0L, match("hosp", st$events))) {
    for (case in names(cases)) {
      x <- cases[[case]]
      dates <- x$dates[match(st$events, ev)]
      death_known <- !is.na(dates[st$events == "death"])
      branches <- if (death_known) 1L else 1:3
      for (branch in branches) {
        ll <- .cd_loglik(
          dates, bg[1], branch, bg, x$tobs, x$tobs, win, pars, st, D, nerr,
          entry = entry
        )
        for (s in 1:2) {
          bf <- brute_branch_loglik(
            dates, branch, bg, x$tobs, x$tobs, win, pars, st, D, nerr,
            s = s, entry = entry
          )
          expect_equal(ll[s], bf,
            tolerance = 1e-8,
            label = paste(case, branch, entry, s)
          )
        }
      }
    }
  }
  # a known pathway outside the branches has no branch term
  x <- cases$hosp_missing
  dates <- x$dates[match(st$events, ev)]
  ll <- .cd_loglik(
    dates, bg[1], 0L, bg, x$tobs, x$tobs, win, pars, st, D, nerr
  )
  up <- .cd_upward(
    dates, bg[1], x$tobs, x$tobs, win, pars, st, D, nerr
  )
  expect_equal(ll, up$loglik, tolerance = 1e-12)
})

test_that("the likelihood recovers the branch probability", {
  set.seed(6)
  delays <- chronodist_delays(
    c("onset", "hosp"), c("hosp", "death"),
    pathway = list(c("alive", "dead"), "dead")
  )
  obs_time <- as.Date("2025-02-10")
  sim <- simulate_chronodist(
    300, delays,
    mean = c(3, 6), sd = c(1.5, 3),
    start = as.Date("2025-01-01"), end = obs_time,
    pathway_probs = c(alive = 0.7, dead = 0.3), prop_missing = 0.1,
    prob_error = 0.01, obs_time = obs_time, branches = c("dead", "alive")
  )
  d <- as_epidist_chronodist_model(
    sim$observed, delays,
    pathway = "pathway", obs_time = obs_time,
    max_delay = 25, branches = c("dead", "alive")
  )
  expect_true(any(d$cd_branch == 3L))
  st <- attr(d, "structure")
  bg <- match(c("dead", "alive"), st$pathways)
  D <- 25L
  pmf_of <- function(mean, sd) {
    cv2 <- (sd / mean)^2
    return(.cd_pmf(
      "lognormal", list(log(mean) - log(1 + cv2) / 2, sqrt(log(1 + cv2))), D
    ))
  }
  pmf <- list(pmf_of(3, 1.5), pmf_of(6, 3))
  cols <- paste0("cd_d", seq_along(st$events))
  total_ll <- function(prob) {
    pars <- list(pmf = pmf, perror = 0.01, pmiss = 0.1, prob = prob)
    return(sum(vapply(seq_len(nrow(d)), function(i) {
      dates <- unlist(d[i, cols], use.names = FALSE)
      dates[dates == -100000L] <- NA
      return(.cd_loglik(
        dates, d$cd_pathway[i], d$cd_branch[i], bg, d$cd_tobs[i], 0L, 1L,
        pars, st, D, attr(d, "n_err_days")
      ))
    }, numeric(1))))
  }
  grid <- seq(0.1, 0.5, by = 0.05)
  ll <- vapply(grid, total_ll, numeric(1))
  # the realised share of deaths in the line list, which the estimate tracks
  dead <- mean(sim$true$pathway == "dead")
  expect_lte(abs(grid[which.max(ll)] - dead), 0.05)
  expect_lte(abs(grid[which.max(ll)] - 0.3), 0.1)
})

test_that("sampling a latent branch gives its posterior probability", {
  set.seed(8)
  toy <- toy_branch_structure()
  st <- toy$st
  bg <- match(c("dead", "alive"), st$pathways)
  D <- 5L
  pars <- toy_pars(D, n = 1)
  pars$prob <- 0.4
  pars <- lapply(pars, function(p) {
    if (is.list(p)) {
      return(lapply(p, function(m) {
        return(m[rep(1, 2000), ])
      }))
    }
    return(rep(p, 2000))
  })
  ev <- c("onset", "report", "hosp", "death")
  x <- toy_cases()$only_report
  dates <- x$dates[match(st$events, ev)]
  smp <- .cd_sample_row(
    dates, bg[1], 3L, bg, x$tobs, 0L, 1L, pars, st, D, 20L
  )
  br <- .cd_branch_upward(
    dates, 3L, bg, x$tobs, 0L, 1L, pars, st, D, 20L, 0L
  )
  p_dead <- .cd_branch_weights(br, pars$prob)$p_branch[1, 1]
  dead_draws <- !is.na(smp$true[, st$events == "death"])
  expect_equal(mean(dead_draws), p_dead, tolerance = 0.05)
  expect_setequal(st$events[smp$events], ev)
  # deaths are only sampled on the dead branch and follow hospitalisation
  hosp <- smp$true[dead_draws, st$events == "hosp"]
  death <- smp$true[dead_draws, st$events == "death"]
  expect_true(all(death >= hosp))
})
