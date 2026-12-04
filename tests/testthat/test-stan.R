skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

stan_cache <- new.env()

# Compile the Stan functions once and reuse them across tests. The lpmf
# depends on the dpars of `data`, so models with other dpars use their own
# `key`. Compiling the same code twice in a session does not expose the
# functions again.
stan_fns <- function(data, key = "fns") {
  if (is.null(stan_cache[[key]])) {
    code <- paste(
      "functions {",
      primarycensored::pcd_load_stan_functions(),
      .cd_stan_functions(),
      .cd_stan_lpmf(data),
      "}",
      sep = "\n"
    )
    f <- cmdstanr::write_stan_file(code)
    mod <- cmdstanr::cmdstan_model(f,
      force_recompile = FALSE,
      compile_standalone = TRUE
    )
    stan_cache[[key]] <- mod$functions
  }
  return(stan_cache[[key]])
}

rows <- function(m) {
  return(lapply(seq_len(nrow(m)), function(i) {
    return(m[i, ])
  }))
}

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
      up <- .cd_upward(
        dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, nerr
      )
      sd <- dates
      sd[is.na(sd)] <- -100000L
      ll_stan <- fns$chronodist_ll(
        sd, 1L, x$tobs, 0L, 1L,
        lapply(pars$pmf, function(m) m[1, ]),
        pars$perror, rep(if (rt) pars$pmiss else -1, 4), 0, 0L,
        rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
        rows(toy$st$order),
        toy$st$depth, D, log(nerr), 0L
      )
      expect_equal(ll_stan, up$loglik,
        tolerance = 1e-6,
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
  up <- .cd_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, 30)
  lp <- fns$chronodist_lpmf(
    c(4L, 4L), rep(0.8, 2), rep(0.5, 2), rep(2, 2), rep(2, 2), rep(2.5, 2),
    rep(1.5, 2), rep(pars$perror, 2), rep(pars$pmiss, 2),
    c(1L, 1L), rep(x$tobs, 2), c(0L, 0L), c(1L, 1L),
    rep(dates[1], 2), rep(dates[2], 2), rep(dates[3], 2), rep(dates[4], 2),
    c(1L, 1L), c(0L, 0L), c(1, 2),
    rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
    rows(toy$st$order), toy$st$depth, 1L, D, log(30), 0L, c(1L, 1L),
    numeric(0)
  )
  # two rows with weights 1 and 2 give three times one individual
  up$loglik <- 3 * up$loglik
  expect_equal(lp, up$loglik, tolerance = 1e-6)
  # with hospital admission as the entry event
  entry <- match("hosp", toy$st$events)
  up <- .cd_upward(
    dates, 1L, x$tobs, 0L, 10L, pars, toy$st, D, 30,
    entry = entry
  )
  lp <- fns$chronodist_lpmf(
    c(4L, 4L), rep(0.8, 2), rep(0.5, 2), rep(2, 2), rep(2, 2), rep(2.5, 2),
    rep(1.5, 2), rep(pars$perror, 2), rep(pars$pmiss, 2),
    c(1L, 1L), rep(x$tobs, 2), c(0L, 0L), c(10L, 10L),
    rep(dates[1], 2), rep(dates[2], 2), rep(dates[3], 2), rep(dates[4], 2),
    c(1L, 1L), c(0L, 0L), c(1, 2),
    rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
    rows(toy$st$order), toy$st$depth, 1L, D, log(30), entry, c(1L, 1L),
    numeric(0)
  )
  expect_equal(lp, 3 * up$loglik, tolerance = 1e-6)
})

test_that("the generated lpmf passes gengamma parameters as R does", {
  skip_if_not_installed("flexsurv")
  delays <- chronodist_delays("onset", "report", family = "gengamma")
  st <- .delay_structure(delays)
  D <- 8L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03")
  )
  data <- as_epidist_chronodist_model(ll, delays, max_delay = D)
  code <- paste(
    "functions {",
    primarycensored::pcd_load_stan_functions(),
    .cd_stan_functions(),
    .cd_stan_lpmf(data),
    "}",
    sep = "\n"
  )
  mod <- cmdstanr::cmdstan_model(
    cmdstanr::write_stan_file(code),
    compile_standalone = TRUE
  )
  mu <- 1
  sigma <- 0.5
  Q <- 0.7
  pars <- list(
    pmf = list(.cd_pmf("gengamma", list(mu, sigma, Q), D)),
    perror = 0.1, pmiss = 0.2
  )
  dates <- c(0L, 2L)[match(st$events, c("onset", "report"))]
  up <- .cd_upward(dates, 1L, 10L, 0L, 1L, pars, st, D, 30)
  lp <- mod$functions$chronodist_lpmf(
    1L, mu, sigma, Q, pars$perror, pars$pmiss,
    1L, 10L, 0L, 1L, dates[1], dates[2], 1L, 0L, 1,
    rows(st$active), rows(st$parent), rows(st$pdelay), rows(st$order),
    st$depth, 1L, D, log(30), 0L, c(1L, 1L), numeric(0)
  )
  expect_equal(lp, up$loglik, tolerance = 1e-6)
})

test_that("log_lik sums to the Stan lpmf of the data", {
  toy <- toy_structure()
  D <- 6L
  for (entry in list(NULL, "hosp")) {
    data <- as_epidist_chronodist_model(
      toy_linelist(), toy$delays,
      max_delay = D, entry = entry,
      obs_time = as.Date("2025-01-10")
    )
    data$n <- c(1, 3, 2)
    fns <- stan_fns(data)
    dp <- toy_dpars(n = 1)
    prep <- mock_prep(data, dp)
    ll <- vapply(
      seq_len(nrow(data)), prep$family$log_lik, numeric(1),
      prep = prep
    )
    N <- nrow(data)
    d <- function(e) data[[paste0("cd_d", e)]]
    lp <- fns$chronodist_lpmf(
      data$y, rep(dp$mu, N), rep(dp$sigma, N), rep(dp$muoh, N),
      rep(dp$shapeoh, N), rep(dp$muhd, N), rep(dp$shapehd, N),
      rep(dp$perror, N), rep(dp$pmiss, N),
      data$cd_pathway, data$cd_tobs, data$cd_tref, data$cd_win,
      d(1), d(2), d(3), d(4), data$cd_stratum, data$cd_branch, data$n,
      rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
      rows(toy$st$order), toy$st$depth, 1L, D,
      log(attr(data, "n_err_days")), .cd_entry_index(data),
      .cd_branch_index(data), numeric(0)
    )
    expect_equal(sum(ll), lp, tolerance = 1e-6, label = toString(entry))
  }
})

test_that("log_lik sums to the Stan lpmf with latent outcome pathways", {
  toy <- toy_branch_structure()
  st <- toy$st
  D <- 6L
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03")),
    report = as.Date(c("2025-01-03", "2025-01-04", NA)),
    hosp = as.Date(c("2025-01-04", NA, "2025-01-05")),
    death = as.Date(c("2025-01-07", NA, NA)),
    grp = c(NA, NA, "alive"), stringsAsFactors = FALSE
  )
  for (entry in list(NULL, "hosp")) {
    data <- as_epidist_chronodist_model(
      ll, toy$delays,
      pathway = "grp", max_delay = D, entry = entry,
      obs_time = as.Date("2025-01-10"), branches = c("dead", "alive")
    )
    data$n <- c(1, 3, 2)
    expect_identical(data$cd_branch, c(1L, 3L, 2L))
    fns <- stan_fns(data, "branch")
    dp <- toy_dpars(n = 1)
    dp$prob <- 0.3
    prep <- mock_prep(data, dp)
    lls <- vapply(
      seq_len(nrow(data)), prep$family$log_lik, numeric(1),
      prep = prep
    )
    N <- nrow(data)
    spec <- .cd_dpar_spec(data)
    args <- c(
      list(data$y),
      lapply(spec$dpars, function(x) {
        return(rep(dp[[x]], N))
      }),
      lapply(.cd_vint_cols(data), function(x) {
        return(data[[x]])
      }),
      list(
        data$n, rows(st$active), rows(st$parent), rows(st$pdelay),
        rows(st$order), st$depth, 1L, D, log(attr(data, "n_err_days")),
        .cd_entry_index(data), .cd_branch_index(data), numeric(0)
      )
    )
    lp <- do.call(fns$chronodist_lpmf, args)
    expect_equal(sum(lls), lp, tolerance = 1e-6, label = toString(entry))
  }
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
  st <- .delay_structure(delays)
  D <- 12L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), icu = as.Date(NA), death = as.Date(NA)
  )
  fns <- stan_fns(as_epidist_chronodist_model(ll, delays, max_delay = D))
  pmf <- list(
    .cd_pmf("lognormal", list(0.8, 0.5), D),
    .cd_pmf("gamma", list(2, 1), D),
    .cd_pmf("weibull", list(1.5, 4), D),
    .cd_pmf("lognormal", list(1.2, 0.6), D)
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
  # Real time with the observation time within the grid only. Elsewhere the
  # Stan and R likelihoods disagree (#26).
  for (growth in c(FALSE, TRUE)) {
    pars <- list(
      pmf = pmf, perror = 0.1, pmiss = 0.2,
      pgrowth = if (growth) 0.05 else NULL
    )
    for (case in names(cases)) {
      dates <- cases[[case]][match(st$events, ev)]
      tobs <- max(dates, na.rm = TRUE) + 3L
      win <- if (growth) 80L else 1L
      tref <- if (growth) tobs else 0L
      up <- .cd_upward(dates, 1L, tobs, tref, win, pars, st, D, nerr)
      sd <- dates
      sd[is.na(sd)] <- -100000L
      ll_stan <- fns$chronodist_ll(
        sd, 1L, tobs, tref, win, lapply(pmf, function(m) m[1, ]),
        pars$perror, rep(pars$pmiss, length(st$events)),
        if (growth) pars$pgrowth else 0,
        as.integer(growth),
        rows(st$active), rows(st$parent), rows(st$pdelay), rows(st$order),
        st$depth, D, log(nerr), 0L
      )
      expect_equal(ll_stan, up$loglik,
        tolerance = 1e-6,
        label = paste(case, growth)
      )
    }
  }
})

test_that("the Stan likelihood matches R with per-event missingness", {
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
  pars <- toy_pars(D, n = 1)
  pars$pmiss <- toy_pmiss_event(1)[, match(toy$st$events, ev), drop = FALSE]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    up <- .cd_upward(
      dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, nerr
    )
    sd <- dates
    sd[is.na(sd)] <- -100000L
    ll_stan <- fns$chronodist_ll(
      sd, 1L, x$tobs, 0L, 1L,
      lapply(pars$pmf, function(m) m[1, ]),
      pars$perror, pars$pmiss[1, ], 0, 0L,
      rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
      rows(toy$st$order),
      toy$st$depth, D, log(nerr), 0L
    )
    expect_equal(ll_stan, up$loglik, tolerance = 1e-6, label = case)
  }
})

test_that("the Stan likelihood matches R with an entry event", {
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_chronodist_model(ll, toy$delays, max_delay = D)
  fns <- stan_fns(data)
  nerr <- 30L
  win <- 15L
  ev <- c("onset", "report", "hosp", "death")
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, n = 1, growth = growth)
    pg <- if (growth) pars$pgrowth else 0
    for (entry in match(c("hosp", "report", "death"), toy$st$events)) {
      lnorm <- fns$chronodist_entry_lnorm(
        lapply(pars$pmf, function(m) m[1, ]), toy$st$parent[1, ],
        toy$st$pdelay[1, ], entry, toy$st$depth[1], win, pg,
        as.integer(growth), D
      )
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        up <- .cd_upward(
          dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D, nerr,
          entry = entry
        )
        sd <- dates
        sd[is.na(sd)] <- -100000L
        ll_stan <- fns$chronodist_ll(
          sd, 1L, x$tobs, x$tobs, win,
          lapply(pars$pmf, function(m) m[1, ]),
          pars$perror, rep(pars$pmiss, 4), pg, as.integer(growth),
          rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
          rows(toy$st$order),
          toy$st$depth, D, log(nerr), entry
        )
        expect_equal(ll_stan - lnorm, up$loglik,
          tolerance = 1e-6,
          label = paste(case, entry, growth)
        )
      }
    }
  }
})

test_that("the generated lpmf matches R with latent outcome pathways", {
  toy <- toy_branch_structure()
  st <- toy$st
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA), grp = NA
  )
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    pathway = "grp", max_delay = D,
    branches = c("dead", "alive")
  )
  fns <- stan_fns(data, "branch")
  bg <- match(c("dead", "alive"), st$pathways)
  pars <- toy_pars(D, n = 1)
  pars$prob <- 0.3
  ev <- c("onset", "report", "hosp", "death")
  x <- list(
    toy_cases()$all_observed, toy_cases()$only_report,
    toy_cases()$death_truncated
  )
  branch <- c(1L, 3L, 2L)
  dates <- lapply(x, function(r) r$dates[match(st$events, ev)])
  stan_dates <- lapply(seq_along(st$events), function(e) {
    return(vapply(dates, function(d) {
      if (is.na(d[e])) {
        return(-100000L)
      }
      return(d[e])
    }, integer(1)))
  })
  tobs <- vapply(x, `[[`, integer(1), "tobs")
  win <- 10L
  for (entry in c(0L, match("hosp", st$events))) {
    expected <- sum(vapply(seq_along(x), function(i) {
      return(.cd_loglik(
        dates[[i]], bg[1], branch[i], bg, tobs[i], 0L, win, pars, st, D,
        30L,
        entry = entry
      ))
    }, numeric(1)))
    args <- c(
      list(rep(1L, 3)),
      lapply(c(0.8, 0.5, 2, 2, 2.5, 1.5), rep, 3),
      list(rep(pars$perror, 3), rep(pars$pmiss, 3), rep(pars$prob, 3)),
      list(rep(bg[1], 3), tobs, rep(0L, 3), rep(win, 3)),
      stan_dates,
      list(
        rep(1L, 3), branch, rep(1, 3),
        rows(st$active), rows(st$parent), rows(st$pdelay), rows(st$order),
        st$depth, 1L, D, log(30), entry, bg, numeric(0)
      )
    )
    lp <- do.call(fns$chronodist_lpmf, args)
    expect_equal(lp, expected, tolerance = 1e-6, label = paste(entry))
  }
})
