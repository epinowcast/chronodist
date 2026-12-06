# Per-event error and missingness: each event's offset to the shared
# probability on the logit scale, fixed at 0 unless the formula names it.

per_event_data <- function(...) {
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", NA)),
    report = as.Date(c("2025-01-03", "2025-01-06", "2025-01-05")),
    hosp = as.Date(c(NA, "2025-01-05", "2025-01-07"))
  )
  return(suppressMessages(as_epidist_chronodist_model(
    ll, delays,
    primary = "uniform", max_delay = 6, ...
  )))
}

per_event_prep <- function(data, formula) {
  fam <- epidist::epidist_family(data, brms::lognormal())
  f <- epidist::epidist_formula(data, fam, formula)
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, f)
  )
  return(list(
    formula = f, data = agg,
    prior = epidist::epidist_prior(agg, fam, f, NULL)
  ))
}

test_that("offsets are fixed at zero unless the formula names them", {
  data <- per_event_data()
  offsets <- unlist(.cd_dpar_spec(data)$offsets, use.names = FALSE)
  off <- per_event_prep(data, mu ~ 1)
  expect_identical(
    off$formula$pfix[offsets], stats::setNames(as.list(rep(0, 6)), offsets)
  )
  expect_false(any(offsets %in% off$prior$dpar))
  expect_true(all(c("perror", "pmiss") %in% off$prior$dpar))
  expect_identical(attr(off$data, "cd_fixed")[offsets], off$formula$pfix[offsets])

  on <- per_event_prep(
    data, brms::bf(mu ~ 1, perrorhosp ~ 1, pmissonset ~ 1)
  )
  expect_null(on$formula$pfix$perrorhosp)
  expect_null(on$formula$pfix$pmissonset)
  expect_identical(on$formula$pfix$perroronset, 0)
  pick <- function(dp) {
    return(on$prior$prior[
      on$prior$dpar == dp & on$prior$class == "Intercept"
    ])
  }
  expect_identical(pick("perrorhosp"), "normal(0, 1)")
  expect_identical(pick("pmissonset"), "normal(0, 1)")
  expect_false("perroronset" %in% on$prior$dpar)
  # A value given in the formula is kept.
  set <- per_event_prep(data, brms::bf(mu ~ 1, perrorhosp = 0.5))
  expect_identical(set$formula$pfix$perrorhosp, 0.5)
})

test_that("parameters are fixed unless a formula frees them", {
  fixed <- list(
    a = list(value = 0, freed_by = "a"),
    b = list(value = 3, freed_by = c("a", "b"))
  )
  pfix <- function(...) {
    return(.cd_fix_dpars(brms::bf(mu ~ 1, ...), fixed)$pfix)
  }
  expect_identical(pfix(), list(a = 0, b = 3))
  expect_identical(pfix(a = 0), list(a = 0, b = 3))
  expect_identical(pfix(a = 0.2), list(a = 0.2))
  expect_length(pfix(a ~ 1), 0)
  expect_identical(pfix(b ~ 1), list(a = 0))
  expect_identical(pfix(a = 0.2, b = 2), list(a = 0.2, b = 2))
})

test_that("the R likelihood matches brute force with per-event errors", {
  toy <- toy_structure()
  ev <- c("onset", "report", "hosp", "death")
  D <- 4L
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D)
    pars$perror <- cbind(c(0.02, 0.05), c(0.3, 0.2), c(0.1, 0.15), 0.4)[
      , match(toy$st$events, ev)
    ]
    if (rt) pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      tobs <- if (rt) x$tobs else Inf
      tref <- x$tobs - 2L
      up <- .cd_upward(dates, 1L, tobs, tref, 3L, pars, toy$st, D)
      cf <- .cd_closed(dates, 1L, tobs, tref, 3L, pars, toy$st, D)
      for (s in 1:2) {
        bf <- brute_loglik(dates, 1L, tobs, tref, 3L, pars, toy$st, D, s = s)
        expect_equal(up$loglik[s], bf,
          tolerance = 1e-8, label = paste(case, rt, s)
        )
        expect_equal(cf[s], bf,
          tolerance = 1e-8, label = paste("closed", case, rt, s)
        )
      }
    }
  }
})

test_that("the closed form matches the grid with per-event errors", {
  toy <- toy_structure()
  st <- toy$st
  withr::local_seed(11)
  for (i in 1:100) {
    D <- sample(3:6, 1)
    pars <- random_pars(D, stats::runif(1) < 0.5, TRUE, 4, TRUE)
    x <- random_case(st, D)
    win <- sample(c(1L, 9L), 1)
    tref <- x$tobs - sample(0:3, 1)
    up <- .cd_upward(x$dates, 1L, x$tobs, tref, win, pars, st, D)
    cf <- .cd_closed(x$dates, 1L, x$tobs, tref, win, pars, st, D)
    expect_equal(cf, up$loglik, tolerance = 1e-10, label = paste("case", i))
  }
})

test_that("the Stan likelihood matches R with per-event errors", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform"
  )
  fns <- compile_cd_functions(data)
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D, n = 1)
  pars$pmiss <- toy_pmiss_event(1)[, match(toy$st$events, ev), drop = FALSE]
  pars$perror <- matrix(c(0.02, 0.3, 0.1, 0.4), 1)[
    , match(toy$st$events, ev),
    drop = FALSE
  ]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    up <- .cd_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D)
    sd <- dates
    sd[is.na(sd)] <- .cd_missing_date
    ll_stan <- fns$chronodist_ll(
      sd, 1L, x$tobs, 0L, 1L,
      lapply(pars$pmf, function(m) m[1, ]),
      lapply(pars$pmf, function(m) cumsum(m[1, ])),
      pars$perror[1, ], pars$pmiss[1, ], 0, 0L, numeric(1),
      rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
      rows(toy$st$order), toy$st$depth, D, 0L
    )
    expect_equal(ll_stan, up$loglik + up$lnorm,
      tolerance = 1e-10, label = case
    )
  }
})

# The lpmf of the Ebola strata line list with per-event offsets. `free`
# names the offsets the model frees, and `offsets` gives their values, one
# per row. The rest are fixed at zero.
offset_lpmf <- function(free, offsets = list(), stratum = 1L) {
  data <- as_epidist_chronodist_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  fixed <- .cd_fixed(data)
  attr(data, "cd_fixed") <- fixed[setdiff(names(fixed), free)]
  data$cd_stratum <- 1L
  attr(data, "cd_srow") <- 1L
  attr(data, "cd_spmf") <- matrix(1L, 1, nrow(attr(data, "delays")))
  fns <- compile_cd_functions(data)
  p <- strata_pars()
  dp <- c(
    stats::setNames(
      as.list(c(p$mu[1, ], p$shape[1, ])[as.vector(rbind(1:4, 5:8))]),
      unlist(.cd_delay_dpars(attr(data, "delays")))
    ),
    list(perror = 0.1, pmiss = 0.2),
    offsets
  )
  return(do.call(fns$chronodist_lpmf, cd_lpmf_args(data, dp)))
}

test_that("offsets fixed at zero or freed at zero give the shared lpmf", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  data <- as_epidist_chronodist_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  offsets <- .cd_dpar_spec(data)$offsets
  shared <- offset_lpmf(character(0))
  # The shared model is the R likelihood with one perror and pmiss.
  p <- strata_pars()
  ref <- strata_lpmf(
    ebola_fns(), data, rep(1L, nrow(data)), data$n,
    p$mu[c(1, 1, 1), ], p$shape[c(1, 1, 1), ], rep(0.1, 3), rep(0.2, 3)
  )
  expect_equal(shared, ref[["expected"]], tolerance = 1e-10)
  # Every offset freed and set to zero changes nothing.
  free <- unlist(offsets, use.names = FALSE)
  zeros <- stats::setNames(as.list(rep(0, length(free))), free)
  expect_equal(offset_lpmf(free, zeros), shared, tolerance = 1e-12)
  # Freed offsets that move each event to the same probability as a
  # different shared value give that shared model.
  moved <- stats::setNames(
    as.list(rep(stats::qlogis(0.15) - stats::qlogis(0.1), length(offsets$perror))),
    offsets$perror
  )
  ref15 <- strata_lpmf(
    ebola_fns(), data, rep(1L, nrow(data)), data$n,
    p$mu[c(1, 1, 1), ], p$shape[c(1, 1, 1), ], rep(0.15, 3), rep(0.2, 3)
  )
  expect_equal(
    offset_lpmf(offsets$perror, moved), ref15[["expected"]],
    tolerance = 1e-10
  )
})

test_that("the lpmf matches R with different per-event rates", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  data <- as_epidist_chronodist_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform"
  )
  st <- attr(data, "structure")
  offsets <- .cd_dpar_spec(data)$offsets
  n_e <- length(st$events)
  pe <- seq(0.02, 0.3, length.out = n_e)
  pm <- seq(0.4, 0.05, length.out = n_e)
  dp <- c(
    stats::setNames(
      as.list(stats::qlogis(pe) - stats::qlogis(0.1)), offsets$perror
    ),
    stats::setNames(
      as.list(stats::qlogis(pm) - stats::qlogis(0.2)), offsets$pmiss
    )
  )
  lp <- offset_lpmf(unlist(offsets, use.names = FALSE), dp)
  p <- strata_pars()
  max_d <- attr(data, "max_delay")
  pars <- list(
    pmf = lapply(1:4, function(k) {
      return(.cd_pmf("gamma", list(p$mu[1, k], p$shape[1, k]), max_d))
    }),
    perror = matrix(pe, 1), pmiss = matrix(pm, 1)
  )
  dcols <- paste0("cd_d", seq_len(n_e))
  expected <- sum(vapply(seq_len(nrow(data)), function(i) {
    dates <- as.integer(unlist(data[i, dcols]))
    dates[dates == .cd_missing_date] <- NA
    up <- .cd_upward(
      dates, data$cd_pathway[i], data$cd_tobs[i], data$cd_tref[i],
      data$cd_win[i], pars, st, max_d
    )
    return(data$n[i] * up$loglik)
  }, numeric(1)))
  expect_equal(lp, expected, tolerance = 1e-10)
})

test_that("simulate_chronodist() takes an error probability per event", {
  withr::local_seed(3)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    4000, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    pmiss = 0, perror = c(report = 0.3, onset = 0, hosp = 0.1)
  )
  rate <- colMeans(as.matrix(sim$error[c("onset", "report", "hosp")]))
  expect_equal(unname(rate), c(0, 0.3, 0.1), tolerance = 0.1)
  expect_identical(rate[["onset"]], 0)
  expect_error(
    simulate_chronodist(
      10, delays,
      mean = c(3, 5), sd = c(2, 3),
      start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
      perror = c(0.1, 0.2)
    ),
    "perror"
  )
  # A single value is shared, and draws the same dates as before.
  withr::local_seed(4)
  one <- simulate_chronodist(
    50, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    perror = 0.2
  )
  withr::local_seed(4)
  each <- simulate_chronodist(
    50, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    perror = c(onset = 0.2, report = 0.2, hosp = 0.2)
  )
  expect_identical(one, each)
})

test_that("probability draws report each event from shared and offset", {
  data <- as_epidist_chronodist_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_time = as.Date("2025-01-10"), primary = "uniform"
  )
  dp <- toy_dpars(n = 3)
  idx <- toy_index(3)
  shared <- .cd_prob_draws(mock_prep(data, dp), data, idx, rows = 1:2)
  expect_named(
    shared, c(".row", ".chain", ".iteration", ".draw", "perror", "pmiss")
  )
  dp$perrorhosp <- rep(1, 3)
  out <- .cd_prob_draws(mock_prep(data, dp), data, idx, rows = 1:2)
  offsets <- .cd_dpar_spec(data)$offsets$perror
  expect_named(
    out, c(".row", ".chain", ".iteration", ".draw", offsets, "pmiss")
  )
  expect_equal(out$perroronset, rep(dp$perror, 2), tolerance = 1e-12)
  expect_equal(
    out$perrorhosp, rep(stats::plogis(stats::qlogis(dp$perror) + 1), 2),
    tolerance = 1e-12
  )
  labels <- .cd_prob_label(c("perror", "perrorhosp", "pmiss", "pmissonset"))
  expect_identical(
    labels, c("Error", "Error (hosp)", "Missing", "Missing (onset)")
  )
})

test_that("a fit recovers different error rates for three events", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
    "CmdStan not installed"
  )
  withr::local_seed(7)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  truth <- c(onset = 0.02, report = 0.25, hosp = 0.02)
  sim <- simulate_chronodist(
    600, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01"),
    pmiss = 0.1, perror = truth, max_delay = 20
  )
  data <- suppressMessages(as_epidist_chronodist_model(
    sim$observed, delays,
    max_delay = 20, primary = "uniform"
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, perrorreport ~ 1),
    family = brms::lognormal(), backend = "cmdstanr", chains = 2,
    iter = 600, refresh = 0, seed = 1, cores = 2
  ))
  draws <- chronodist_prob_draws(fit)
  qi <- function(x) stats::quantile(x, c(0.025, 0.975))
  expect_true(all(c("perrorreport", "perroronset") %in% names(draws)))
  report <- qi(draws$perrorreport)
  expect_true(report[1] < truth[["report"]] && report[2] > truth[["report"]])
  onset <- qi(draws$perroronset)
  expect_true(onset[1] < 0.1 && onset[2] < report[1])
  expect_identical(draws$perroronset, draws$perrorhosp)
})
