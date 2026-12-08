max_delay_linelist <- function() {
  onset <- as.Date("2025-01-01") + 0:39
  return(data.frame(
    onset = onset,
    report = onset + rep(2:5, 10)
  ))
}

test_that("the default max_delay is set from the recorded delays", {
  delays <- epidisttree_delays("onset", "report")
  ll <- max_delay_linelist()
  d <- suppressMessages(as_epidist_tree_model(ll, delays))
  q <- stats::quantile(rep(2:5, 10), 0.95, names = FALSE)
  expect_identical(
    unname(attr(d, "max_delay")), as.integer(ceiling(2 * q) + 1)
  )
  expect_message(
    as_epidist_tree_model(ll, delays),
    "max_delay. of onsetreport = 11 days, set from the recorded delays"
  )
})

test_that("obs_time_threshold scales the default max_delay", {
  delays <- epidisttree_delays("onset", "report")
  ll <- max_delay_linelist()
  d <- suppressMessages(
    as_epidist_tree_model(ll, delays, obs_time_threshold = 3)
  )
  expect_identical(unname(attr(d, "max_delay")), 16L)
})

test_that("a few wrong dates do not set the default max_delay", {
  delays <- epidisttree_delays("onset", "report")
  ll <- max_delay_linelist()
  ll$report[1] <- ll$onset[1] + 100
  d <- suppressMessages(as_epidist_tree_model(ll, delays))
  expect_lt(attr(d, "max_delay"), 20L)
})

test_that("negative delays discount as many of the longest delays", {
  delays <- epidisttree_delays("onset", "report")
  clean <- max_delay_linelist()
  # Wrong report dates: as many before onset as long after it.
  onset <- as.Date("2025-03-01") + 0:5
  wrong <- data.frame(
    onset = onset,
    report = onset + c(60, 90, 120, -20, -45, -70)
  )
  ll <- rbind(clean, wrong)
  d <- suppressMessages(as_epidist_tree_model(ll, delays))
  d_clean <- suppressMessages(as_epidist_tree_model(clean, delays))
  expect_identical(attr(d, "max_delay"), attr(d_clean, "max_delay"))
  expect_message(
    as_epidist_tree_model(ll, delays),
    "3 of the longest recorded delays are left out"
  )
})

test_that("nothing is discounted when negative delays are the majority", {
  out <- .edt_discount_wrong(c(-5, -3, -1, 2, 4))
  expect_identical(as.vector(out), c(2, 4))
  expect_identical(attr(out, "discounted"), 0L)
  out <- .edt_discount_wrong(c(-5, 2, 4))
  expect_identical(as.vector(out), 2)
  expect_identical(attr(out, "discounted"), 1L)
  out <- .edt_discount_wrong(c(-1, -2, NA))
  expect_length(out, 0L)
  expect_identical(attr(out, "discounted"), 0L)
  out <- .edt_discount_wrong(c(3, NA, 1, -4, 9))
  expect_identical(as.vector(out), c(1, 3))
  expect_identical(attr(out, "discounted"), 1L)
})

test_that("long delays are kept when no delay is negative", {
  delays <- epidisttree_delays("onset", "report")
  # A cluster of late reports with no report before onset.
  onset <- as.Date("2025-01-01") + 0:49
  late <- c(110, 125, 140, 160, 180)
  ll <- data.frame(onset = onset, report = onset + c(rep(2:6, 9), late))
  d <- suppressMessages(as_epidist_tree_model(ll, delays))
  q <- stats::quantile(c(rep(2:6, 9), late), 0.95, names = FALSE)
  expect_identical(
    unname(attr(d, "max_delay")), as.integer(ceiling(2 * q) + 1)
  )
  expect_gt(attr(d, "max_delay"), max(late))
})

test_that("the default max_delay uses every delay of every pathway", {
  delays <- epidisttree_delays(
    c("onset", "onset", "hosp"), c("report", "hosp", "death"),
    pathway = list(c("a", "b"), "b", "b")
  )
  onset <- as.Date("2025-01-01") + 0:19
  ll <- data.frame(
    pathway = rep(c("a", "b"), 10),
    onset = onset,
    report = onset + 1,
    hosp = as.Date(ifelse(seq_len(20) %% 2 == 0, onset + 2, NA)),
    death = as.Date(ifelse(seq_len(20) %% 2 == 0, onset + 12, NA)),
    stringsAsFactors = FALSE
  )
  d <- suppressMessages(
    as_epidist_tree_model(ll, delays, pathway = "pathway")
  )
  expect_identical(
    attr(d, "max_delay"), c(onsetreport = 3L, onsethosp = 5L, hospdeath = 21L)
  )
})

test_that("delays into the same event are kept apart", {
  # Onset to death in two people and hosp to death in the rest. Pooled,
  # the 95th percentile would miss the onset to death delay.
  delays <- epidisttree_delays(
    c("onset", "onset", "hosp"), c("death", "hosp", "death"),
    pathway = list("a", "b", "b")
  )
  onset <- as.Date("2025-01-01") + 0:39
  b <- seq_len(40) > 2
  ll <- data.frame(
    pathway = ifelse(b, "b", "a"),
    onset = onset,
    hosp = as.Date(ifelse(b, onset + 1, NA)),
    death = onset + ifelse(b, 2, 20),
    stringsAsFactors = FALSE
  )
  d <- suppressMessages(
    as_epidist_tree_model(ll, delays, pathway = "pathway")
  )
  expect_identical(
    attr(d, "max_delay"), c(onsetdeath = 41L, onsethosp = 3L, hospdeath = 3L)
  )
})

test_that("obs_time_threshold must be finite and at least one", {
  delays <- epidisttree_delays("onset", "report")
  ll <- max_delay_linelist()
  expect_no_error(suppressMessages(
    as_epidist_tree_model(ll, delays, obs_time_threshold = 1)
  ))
  for (bad in c(0.5, Inf)) {
    expect_error(
      as_epidist_tree_model(ll, delays, obs_time_threshold = bad),
      "obs_time_threshold"
    )
  }
})

test_that("a given max_delay is used as it is", {
  delays <- epidisttree_delays("onset", "report")
  ll <- max_delay_linelist()
  expect_no_message(
    as_epidist_tree_model(ll, delays, max_delay = 30),
    message = "set from the recorded delays"
  )
  d <- suppressMessages(
    as_epidist_tree_model(ll, delays, max_delay = 30)
  )
  expect_identical(attr(d, "max_delay"), c(onsetreport = 30L))
})

test_that("max_delay must be given when no delay is recorded", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA)),
    report = as.Date(c(NA, "2025-01-05"))
  )
  expect_error(
    as_epidist_tree_model(ll, delays),
    "max_delay"
  )
})

test_that("the default max_delay takes earlier rows off the censored path", {
  # With delays of two to five days, a row whose latest date is three
  # weeks before the observation time cannot be censored. It is near its
  # observation time with a fixed max_delay of 30, but far with the
  # default.
  delays <- epidisttree_delays("onset", "report")
  ll <- max_delay_linelist()
  obs <- as.Date("2025-03-01")
  st <- .edt_delay_structure(delays)
  n_far <- function(data) {
    dates <- as.matrix(data[c("edt_d1", "edt_d2")])
    far <- .edt_row_far(
      dates, data$edt_pathway, data$edt_tobs, st, attr(data, "max_delay")
    )
    return(sum(far > 0L))
  }
  fixed <- as_epidist_tree_model(
    ll, delays,
    obs_date = obs, max_delay = 30
  )
  default <- suppressMessages(
    as_epidist_tree_model(ll, delays, obs_date = obs)
  )
  expect_gt(n_far(default), n_far(fixed))
  # Rows within a tree's depth of max_delay of the observation time stay
  # on the censored path.
  latest <- as.integer(obs - ll$report)
  expect_identical(
    n_far(default), sum(latest >= attr(default, "max_delay") - 1L)
  )
})

test_that("rows past their reach are reported as not censored", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-01") + 0:9,
    report = as.Date("2025-01-03") + 0:9
  )
  expect_message(
    as_epidist_tree_model(
      ll, delays,
      obs_date = as.Date("2025-03-01"), max_delay = 5
    ),
    "Treating 10 rows as not censored"
  )
  expect_message(
    as_epidist_tree_model(
      ll, delays,
      obs_date = as.Date("2025-01-14"), max_delay = 5
    ),
    "Treating 8 rows as not censored"
  )
  expect_no_message(
    as_epidist_tree_model(
      ll, delays,
      obs_date = Inf, max_delay = 5
    ),
    message = "not censored"
  )
})

test_that("one pathway and one delay give Stan arrays, not scalars", {
  # rstan reads a vector of length one as a scalar unless it has a dim.
  delays <- epidisttree_delays("onset", "report")
  d <- suppressMessages(
    as_epidist_tree_model(max_delay_linelist(), delays)
  )
  sdata <- suppressMessages(epidist::epidist(
    d,
    family = brms::lognormal(), fn = brms::make_standata
  ))
  for (name in c("edt_depth", "edt_reach", "edt_Dk", "edt_closed")) {
    expect_length(dim(sdata[[name]]), 1L)
  }
})

test_that("the default max_delay in real time is not capped by truncation", {
  withr::local_seed(1)
  delays <- epidisttree_delays("onset", "report")
  sim <- simulate_epidisttree(
    400, delays,
    mean = 20, sd = 10, start = as.Date("2025-01-01"),
    end = as.Date("2025-04-01"), perror = 0, pmiss = 0, max_delay = 80
  )
  full <- sim$observed
  # The same line list as it stood a month before its end, when many
  # reports had not yet happened.
  cut <- as.Date("2025-03-01")
  early <- full[full$onset <= cut, ]
  early$report[early$report > cut] <- NA
  default_of <- function(ll, obs_date) {
    model <- suppressMessages(as_epidist_tree_model(
      ll, delays,
      obs_date = obs_date, primary = "uniform"
    ))
    return(attr(model, "max_delay"))
  }
  expect_gte(default_of(early, cut), 0.9 * default_of(full, Inf))
})

test_that("too few uncut delays keep the default and warn", {
  onset <- as.Date("2025-01-01") + 0:29
  ll <- data.frame(onset = onset, report = onset + 3)
  # Most reports have not happened by the observation date.
  ll$report[11:30] <- NA
  build <- function() {
    return(suppressMessages(as_epidist_tree_model(
      ll, epidisttree_delays("onset", "report"),
      obs_date = as.Date("2025-01-30"), primary = "uniform"
    )))
  }
  expect_warning(build(), "onsetreport")
  model <- suppressWarnings(build())
  # Twice the 3 days of every recorded delay, and one more.
  expect_identical(unname(attr(model, "max_delay")), 7L)
})
