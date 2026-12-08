# Rows that differ only in where they fall in calendar time share their
# messages below the root. These tests check that sharing them leaves the
# likelihood unchanged.

# Toy line list rows with the same dates relative to their earliest, placed
# at several calendar positions and some repeated, in onset, report, hosp
# and death order.
shifted_linelist <- function(events, base, shifts = c(0, 0, 3, 7, 12)) {
  day0 <- as.Date("2025-01-01")
  out <- do.call(rbind, lapply(shifts, function(s) {
    m <- do.call(rbind, base) + s
    d <- as.data.frame(lapply(seq_len(ncol(m)), function(e) day0 + m[, e]))
    names(d) <- events
    return(d)
  }))
  rownames(out) <- NULL
  return(out)
}

toy_shift_base <- function() {
  return(list(
    c(0, 2, 3, 6), c(0, 2, NA, 5), c(NA, 1, 0, 4), c(0, 1, 2, NA),
    c(NA, 0, NA, NA), c(0, 9, 1, 2), c(1, 2, 3, 6), c(0, NA, NA, NA)
  ))
}

# A tree of depth three, which the closed form does not cover.
deep_delays <- function() {
  return(with_families(chronodist_delays(
    from = c("onset", "onset", "hosp", "icu"),
    to = c("report", "hosp", "icu", "death"),
    name = c("a", "oh", "hi", "id")
  )))
}

deep_shift_base <- function() {
  return(list(
    c(0, 2, 3, 5, 9), c(0, 1, NA, NA, 7), c(NA, 2, 0, 1, NA),
    c(0, 12, 1, 3, NA), c(NA, NA, NA, 0, 4),
    # Rows that differ from the first only in the root's date, including a
    # root long before every other record and one after them all, and a
    # row with only its root recorded.
    c(1, 2, 3, 5, 9), c(NA, 2, 3, 5, 9), c(-30, 0, 1, 3, 7),
    c(12, 0, 1, 2, 5), c(0, NA, NA, NA, NA)
  ))
}

deep_dpars <- function(data) {
  dps <- unlist(.cd_delay_dpars(attr(data, "delays")))
  out <- as.list(ifelse(startsWith(dps, "mu"), 1, 0.6))
  names(out) <- dps
  return(c(out, list(perror = 0.1, pmiss = 0.2)))
}

# The lpmf of `args` summed over row slices, as `reduce_sum` calls it.
# `dpars` names the parameters, which are by row.
sliced_lpmf <- function(fns, args, dpars, slices) {
  n_e <- sum(grepl("^d[0-9]+$", names(args)))
  by_rows <- c(
    "y", "g", "tobs", "tref", "win", "ewin", paste0("d", seq_len(n_e)),
    "stratum", "w", dpars
  )
  return(sum(vapply(slices, function(i) {
    sl <- args
    sl[by_rows] <- lapply(args[by_rows], `[`, i)
    sl$start <- min(i)
    return(do.call(fns$chronodist_lpmf, sl))
  }, numeric(1))))
}

# The Stan lpmf of `data` with shared messages, with every row building its
# own, and the R likelihood summed over rows.
shared_lpmfs <- function(data, dp, fns, lq = NULL) {
  # Parameters the data fixes, such as pmiss without censoring, take their
  # fixed value.
  dp <- dp[setdiff(names(dp), names(.cd_fixed(data)))]
  prep_data <- data
  dpars <- dp
  if (!is.null(lq)) {
    attr(prep_data, "root_lq") <- lq
    dpars <- c(dp, lroot = 0)
  }
  prep <- mock_prep(prep_data, dp)
  expected <- sum(vapply(
    seq_len(nrow(data)), .cd_log_lik, numeric(1),
    prep = prep
  ))
  lpmf_args <- cd_lpmf_args(data, dpars)
  if (!is.null(lq)) lpmf_args$lq <- matrix(lq, ncol = 1L)
  alone <- lpmf_args
  # No row shares its messages: every pattern is 0.
  alone$cix <- lapply(alone$cix, function(x) {
    x[1:3] <- 0L
    return(x)
  })
  n <- nrow(data)
  return(c(
    shared = do.call(fns$chronodist_lpmf, lpmf_args),
    alone = do.call(fns$chronodist_lpmf, alone),
    sliced = sliced_lpmf(
      fns, lpmf_args, names(dpars), list(seq_len(n %/% 3), (n %/% 3 + 1):n)
    ),
    expected = expected
  ))
}

test_that("rows share a pattern only when their messages are the same", {
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  # Rows 1 and 2 share relative dates and are far from their observation
  # times, so they share a pattern though those differ. Row 3 is the same
  # but near its observation time. Row 4 differs in its dates.
  dates <- rbind(
    c(0L, 2L, 3L, 6L), c(0L, 2L, 3L, 6L), c(0L, 2L, 3L, 6L),
    c(0L, 2L, 4L, 6L)
  )
  tobs <- c(40L, 60L, 8L, 40L)
  far <- .cd_row_far(dates, rep(1L, 4), tobs, st, D)
  m <- .cd_row_patterns(dates, rep(1L, 4), tobs, far, st, D)
  expect_identical(m[1, ], m[2, ])
  expect_length(unique(m[, 1]), 3L)
  # Another stratum is another pattern.
  m2 <- .cd_row_patterns(dates, rep(1L, 4), tobs, far, st, D,
    stratum = c(1L, 2L, 1L, 1L)
  )
  expect_false(m2[1, 1] == m2[2, 1])
  # Each pattern has its own room in the store.
  first <- m2[match(unique(m2[, 1]), m2[, 1]), , drop = FALSE]
  expect_true(all(first[, 3] > first[, 2]))
  expect_true(all(first[-1, 2] >= first[-nrow(first), 3]))
  # The root's own date does not enter the messages to it, so rows that
  # differ only in it, or in when their later dates fall, share a pattern.
  day <- function(x) {
    return(as.Date("2025-01-01") + x)
  }
  ll <- data.frame(
    onset = day(c(0, NA, 1, 0)), report = day(c(2, 5, 4, 2)),
    hosp = day(c(3, 6, 5, 4)), death = day(c(6, 9, 8, 6))
  )
  ix <- .cd_data_index(suppressMessages(as_epidist_chronodist_model(
    ll, toy$delays,
    obs_date = Inf, max_delay = D
  )))
  expect_identical(ix$mpat[1:3, 1], rep(ix$mpat[1, 1], 3))
  expect_false(ix$mpat[4, 1] == ix$mpat[1, 1])
  # Grid rows ignore an observation time past their grid and every delay.
  deep <- .cd_delay_structure(deep_delays())
  dd <- rbind(c(0L, 2L, 3L, 5L, 9L), c(0L, 2L, 3L, 5L, 9L))
  far_deep <- .cd_row_far(dd, c(1L, 1L), c(200L, 300L), deep, D)
  md <- .cd_row_patterns(dd, c(1L, 1L), c(200L, 300L), far_deep, deep, D)
  expect_identical(md[1, ], md[2, ])
  md <- .cd_row_patterns(dd, c(1L, 1L), c(12L, 13L), far_deep, deep, D)
  expect_false(md[1, 1] == md[2, 1])
  # Grid rows also leave the root's own date out, as the root adds its
  # evidence row by row.
  dr <- rbind(
    c(0L, 2L, 3L, 5L, 9L), c(1L, 2L, 3L, 5L, 9L), c(NA, 2L, 3L, 5L, 9L),
    c(0L, 2L, 4L, 5L, 9L)
  )
  far_r <- .cd_row_far(dr, rep(1L, 4), rep(300L, 4), deep, D)
  mr <- .cd_row_patterns(dr, rep(1L, 4), rep(300L, 4), far_r, deep, D)
  expect_identical(mr[1:3, 1], rep(mr[1, 1], 3))
  expect_false(mr[4, 1] == mr[1, 1])
  # Their observation time counts, relative to the earliest date below the
  # root, until it passes the grid and every delay from it.
  cap <- 9L + (.cd_reach(deep, D) + deep$depth)[1] + D - 1L
  dc <- dr[c(1L, 2L, 1L, 2L), ]
  check_cap <- function(tobs) {
    far_c <- .cd_row_far(dc, rep(1L, 4), tobs, deep, D)
    return(.cd_row_patterns(dc, rep(1L, 4), tobs, far_c, deep, D)[, 1])
  }
  mc <- check_cap(c(cap - 1L, cap - 1L, cap - 2L, cap - 2L))
  expect_identical(mc[1], mc[2])
  expect_false(mc[1] == mc[3])
  mc <- check_cap(c(cap, cap + 1L, cap + 5L, cap))
  expect_identical(mc, rep(mc[1], 4))
})

test_that("shared closed-form messages leave the lpmf unchanged", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  D <- 6L
  ev <- c("onset", "report", "hosp", "death")
  ll <- shifted_linelist(ev, toy_shift_base())
  dp <- c(toy_dpars(n = 1), pgrowth = 0.05)
  for (primary in c("uniform", "expgrowth", "curve")) {
    for (obs in list(as.Date("2025-01-25"), Inf)) {
      data <- suppressMessages(as_epidist_chronodist_model(
        ll, toy$delays,
        obs_date = obs, max_delay = D, primary = primary
      ))
      fns <- compile_cd_functions(data)
      pars <- dp[c(names(toy_dpars(n = 1)), if (primary == "expgrowth") {
        "pgrowth"
      })]
      lq <- NULL
      if (primary == "curve") {
        withr::local_seed(11)
        lq <- as.vector(toy_lroot(attr(data, "cd_W"), n = 1))
      }
      ix <- .cd_data_index(data)
      expect_lt(max(ix$mpat[, 1]), nrow(data))
      out <- shared_lpmfs(data, pars, fns, lq)
      label <- paste(primary, format(obs))
      # R builds a growing primary's pmfs its own way, which differs from
      # primarycensored in Stan by about 1e-8.
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = if (primary == "expgrowth") 1e-7 else 1e-8, label = label
      )
      expect_equal(out[["shared"]], out[["alone"]],
        tolerance = 1e-12, label = label
      )
      expect_equal(out[["sliced"]], out[["shared"]],
        tolerance = 1e-12, label = label
      )
    }
  }
})

test_that("shared grid messages leave the lpmf unchanged", {
  skip_if_no_cmdstan()
  delays <- deep_delays()
  D <- 8L
  ev <- c("onset", "report", "hosp", "icu", "death")
  ll <- shifted_linelist(ev, deep_shift_base(), shifts = c(0, 0, 4, 30, 45))
  for (primary in c("expgrowth", "curve")) {
    for (obs in list(as.Date("2025-03-01"), Inf)) {
      data <- suppressMessages(as_epidist_chronodist_model(
        ll, delays,
        obs_date = obs, max_delay = D, primary = primary
      ))
      expect_false(any(.cd_pairs(attr(data, "structure"))$closed == 1L))
      fns <- compile_cd_functions(data)
      dp <- deep_dpars(data)
      if (primary == "expgrowth") dp$pgrowth <- -0.03
      lq <- NULL
      if (primary == "curve") {
        withr::local_seed(12)
        lq <- as.vector(toy_lroot(attr(data, "cd_W"), n = 1))
      }
      ix <- .cd_data_index(data)
      expect_lt(max(ix$mpat[, 1]), nrow(data))
      out <- shared_lpmfs(data, dp, fns, lq)
      label <- paste(primary, format(obs))
      # R builds a growing primary's pmfs its own way, which differs from
      # primarycensored in Stan by about 1e-8.
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = if (primary == "expgrowth") 1e-7 else 1e-8, label = label
      )
      expect_equal(out[["shared"]], out[["alone"]],
        tolerance = 1e-12, label = label
      )
      expect_equal(out[["sliced"]], out[["shared"]],
        tolerance = 1e-12, label = label
      )
    }
  }
})

test_that("rows with different offsets never share messages", {
  skip_if_no_cmdstan()
  cases <- list(
    closed = list(
      delays = toy_structure()$delays, D = 6L,
      ev = c("onset", "report", "hosp", "death"),
      base = toy_shift_base(), shifts = c(0, 0, 3, 7, 12),
      obs = as.Date("2025-01-25"), perror_ev = "hosp"
    ),
    grid = list(
      delays = deep_delays(), D = 8L,
      ev = c("onset", "report", "hosp", "icu", "death"),
      base = deep_shift_base(), shifts = c(0, 0, 4, 30, 45),
      obs = as.Date("2025-03-01"), perror_ev = "icu"
    )
  )
  for (case in names(cases)) {
    cs <- cases[[case]]
    ll <- shifted_linelist(cs$ev, cs$base, shifts = cs$shifts)
    # Copies of a row at different shifts share a relative pattern, and
    # half of them have a different covariate.
    n_base <- length(cs$base)
    ll$x <- rep(c(0, 1, 0, 1, 0), each = n_base)
    raw <- suppressMessages(as_epidist_chronodist_model(
      ll, cs$delays,
      obs_date = cs$obs, max_delay = cs$D, primary = "uniform"
    ))
    perror_off <- paste0("perror", cs$perror_ev)
    f <- brms::bf(mu ~ 1, pmissdeath ~ x) +
      brms::lf(stats::as.formula(paste(perror_off, "~ x")))
    fam <- epidist::epidist_family(raw, brms::lognormal())
    agg <- suppressMessages(epidist::epidist_transform_data_model(
      raw, fam, epidist::epidist_formula(raw, fam, f)
    ))
    ix <- .cd_data_index(agg)
    # Messages are still shared, but never between rows whose offsets
    # differ.
    shared <- ix$mpat[, 1] > 0
    expect_lt(length(unique(ix$mpat[shared, 1])), sum(shared), label = case)
    by_pattern <- tapply(agg$x[shared], ix$mpat[shared, 1], function(v) {
      return(length(unique(v)))
    })
    expect_true(all(by_pattern == 1), label = case)

    dp <- deep_dpars(agg)
    by_row <- list(-1 + 1.5 * agg$x, 0.8 * agg$x)
    names(by_row) <- c("pmissdeath", perror_off)
    fns <- compile_cd_functions(agg)
    args <- cd_lpmf_args(agg, c(dp, by_row))
    alone <- args
    # No row shares its messages: every pattern is 0.
    alone$cix <- lapply(alone$cix, function(x) {
      x[1:3] <- 0L
      return(x)
    })
    prep <- mock_prep(agg, c(dp, lapply(by_row, function(v) v[1])))
    for (dpar in names(by_row)) {
      prep$dpars[[dpar]] <- matrix(by_row[[dpar]], nrow = 1)
    }
    expected <- sum(vapply(
      seq_len(nrow(agg)), .cd_log_lik, numeric(1),
      prep = prep
    ))
    lp <- do.call(fns$chronodist_lpmf, args)
    expect_equal(lp, expected, tolerance = 1e-8, label = case)
    expect_equal(lp, do.call(fns$chronodist_lpmf, alone),
      tolerance = 1e-12, label = case
    )
  }
})
