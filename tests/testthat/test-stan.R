skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

stan_fns <- local({
  fns <- NULL
  function(data) {
    if (is.null(fns)) {
      code <- paste(
        "functions {",
        primarycensored::pcd_load_stan_functions(cpp = FALSE),
        chronodist:::.cd_stan_functions(),
        chronodist:::.cd_stan_lpmf(data),
        "}",
        sep = "\n"
      )
      f <- cmdstanr::write_stan_file(code)
      mod <- cmdstanr::cmdstan_model(f, force_recompile = FALSE,
        compile_standalone = TRUE
      )
      fns <<- mod$functions
    }
    fns
  }
})

rows <- function(m) lapply(seq_len(nrow(m)), function(i) m[i, ])

test_that("the Stan likelihood matches the R likelihood", {
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_chronodist_model(ll, toy$delays, max_delay = D)
  fns <- stan_fns(data)
  nerr <- 30L
  ev <- c("onset", "report", "hosp", "death")
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, real_time = rt, n = 1)
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      up <- chronodist:::.cd_upward(
        dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, nerr
      )
      sd <- dates
      sd[is.na(sd)] <- -100000L
      ll_stan <- fns$chronodist_ll(
        sd, 1L, x$tobs, 0L, 1L,
        lapply(pars$pmf, function(m) m[1, ]),
        pars$perror, if (rt) pars$pmiss else -1, 0, 0L,
        rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
        rows(toy$st$order),
        toy$st$depth, D, log(nerr)
      )
      expect_equal(ll_stan, up$loglik, tolerance = 1e-6,
        label = paste(case, rt)
      )
    }
  }
})

test_that("the generated lpmf builds the same delay pmfs as R", {
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_chronodist_model(ll, toy$delays, max_delay = D)
  fns <- stan_fns(data)
  pars <- toy_pars(D, n = 1)
  x <- toy_cases()$all_observed
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  up <- chronodist:::.cd_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, 30)
  lp <- fns$chronodist_lpmf(
    c(4L, 4L), rep(0.8, 2), rep(0.5, 2), rep(2, 2), rep(2, 2), rep(2.5, 2),
    rep(1.5, 2), rep(pars$perror, 2), rep(pars$pmiss, 2),
    c(1L, 1L), rep(x$tobs, 2), c(0L, 0L), c(1L, 1L),
    rep(dates[1], 2), rep(dates[2], 2), rep(dates[3], 2), rep(dates[4], 2),
    c(1L, 1L), c(1, 2),
    rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
    rows(toy$st$order), toy$st$depth, 1L, D, log(30), numeric(0)
  )
  # two rows with weights 1 and 2 give three times one individual
  up$loglik <- 3 * up$loglik
  expect_equal(lp, up$loglik, tolerance = 1e-6)
})

test_that("the Stan likelihood matches R on deep trees and wide grids", {
  # A chain of inner nodes and dates far apart, so most of each grid is
  # away from any recorded date and only the message baselines apply there.
  delays <- chronodist_delays(
    from = c("onset", "onset", "hosp", "icu"),
    to = c("report", "hosp", "icu", "death"),
    family = c("lognormal", "gamma", "weibull", "lognormal"),
    name = c("a", "oh", "hi", "id")
  )
  st <- chronodist:::.delay_structure(delays)
  code <- paste(
    "functions {",
    primarycensored::pcd_load_stan_functions(cpp = FALSE),
    chronodist:::.cd_stan_functions(),
    "}",
    sep = "\n"
  )
  mod <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code),
    force_recompile = FALSE, compile_standalone = TRUE
  )
  fns <- mod$functions
  D <- 12L
  pmf <- list(
    chronodist:::.cd_pmf("lognormal", list(0.8, 0.5), D),
    chronodist:::.cd_pmf("gamma", list(2, 1), D),
    chronodist:::.cd_pmf("weibull", list(1.5, 4), D),
    chronodist:::.cd_pmf("lognormal", list(1.2, 0.6), D)
  )
  ev <- c("onset", "report", "hosp", "icu", "death")
  cases <- list(
    all = c(0L, 3L, 4L, 8L, 15L),
    icu_inner_only = c(0L, 40L, NA, 10L, 18L),
    no_inner = c(0L, 2L, NA, NA, 30L),
    death_only = c(NA, NA, NA, NA, 0L),
    hosp_only = c(NA, 1L, 0L, NA, NA),
    far_error = c(0L, 60L, 2L, NA, NA)
  )
  nerr <- 90L
  # Real time with tobs within the grid only: elsewhere the Stan likelihood
  # drops paths that leave the grid, unlike the R one.
  for (rt in TRUE) {
    for (growth in c(FALSE, TRUE)) {
      pars <- list(
        pmf = pmf, perror = 0.1, pmiss = if (rt) 0.2 else NULL,
        pgrowth = if (growth) 0.05 else NULL
      )
      for (case in names(cases)) {
        dates <- cases[[case]][match(st$events, ev)]
        tobs <- max(dates, na.rm = TRUE) + if (rt) 3L else 100L
        win <- if (growth) 80L else 1L
        tref <- if (growth) tobs else 0L
        up <- chronodist:::.cd_upward(
          dates, 1L, tobs, tref, win, pars, st, D, nerr
        )
        sd <- dates
        sd[is.na(sd)] <- -100000L
        ll_stan <- fns$chronodist_ll(
          sd, 1L, tobs, tref, win, lapply(pmf, function(m) m[1, ]),
          pars$perror, if (rt) pars$pmiss else -1,
          if (growth) pars$pgrowth else 0, as.integer(growth),
          rows(st$active), rows(st$parent), rows(st$pdelay), rows(st$order),
          st$depth, D, log(nerr)
        )
        expect_equal(ll_stan, up$loglik, tolerance = 1e-6,
          label = paste(case, rt, growth)
        )
      }
    }
  }
})
