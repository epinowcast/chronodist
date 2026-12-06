# One observation model: every row has an observation time, `Inf` for none.

# The old retrospective likelihood times the missingness of each event and
# divided by the probability of at least one record.
pmiss_terms <- function(dates, g, pars, st, s = 1) {
  pm <- brute_pm(pars, length(dates), s)
  on <- st$active[g, ] == 1L
  rec <- on & !is.na(dates)
  un <- on & is.na(dates)
  return(
    sum(log1p(-pm[rec])) + sum(log(pm[un])) - log1p(-prod(pm[on]))
  )
}

test_that("obs_time = Inf matches the old retrospective likelihood", {
  toy <- toy_structure()
  ev <- c("onset", "report", "hosp", "death")
  D <- 4L
  nerr <- 15L
  win <- 9L
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, growth = growth)
    old <- pars
    old$pmiss <- NULL
    for (case in names(toy_cases())) {
      dates <- toy_cases()[[case]]$dates[match(toy$st$events, ev)]
      tref <- if (growth) 8L else 0L
      up <- .cd_upward(dates, 1L, Inf, tref, win, pars, toy$st, D, nerr)
      cf <- .cd_closed(dates, 1L, Inf, tref, win, pars, toy$st, D, nerr)
      for (s in 1:2) {
        expected <- brute_loglik(
          dates, 1L, Inf, tref, win, old, toy$st, D, nerr,
          s = s
        ) + pmiss_terms(dates, 1L, pars, toy$st, s)
        label <- paste(case, growth, s)
        expect_equal(up$loglik[s], expected, tolerance = 1e-10, label = label)
        expect_equal(cf[s], expected, tolerance = 1e-10, label = label)
      }
    }
  }
})

test_that("a late observation time leaves the old numerator", {
  # With the observation time at least depth * (D - 1) days after the root
  # window ends, every event has happened, so the likelihood before
  # normalising is the old one times the missingness terms.
  toy <- toy_structure()
  ev <- c("onset", "report", "hosp", "death")
  D <- 4L
  nerr <- 15L
  pars <- toy_pars(D)
  old <- pars
  old$pmiss <- NULL
  late <- 8L + max(toy$st$depth) * (D - 1L)
  for (case in names(toy_cases())) {
    dates <- toy_cases()[[case]]$dates[match(toy$st$events, ev)]
    up <- .cd_upward(dates, 1L, late, 0L, 9L, pars, toy$st, D, nerr)
    on <- toy$st$active[1, ] == 1L
    expected <- brute_loglik(dates, 1L, Inf, 0L, 9L, old, toy$st, D, nerr) +
      pmiss_terms(dates, 1L, pars, toy$st) + log1p(-prod(pars$pmiss[1]^on))
    expect_equal(up$loglik[1] + up$lnorm[1], expected,
      tolerance = 1e-10, label = case
    )
  }
})

test_that("rows near their observation time keep the old likelihood", {
  # Values from the likelihood before the change to one model.
  toy <- toy_structure()
  ev <- c("onset", "report", "hosp", "death")
  D <- 6L
  old <- c(
    -19.436763531069, -19.268097957504, -20.3147655314, -6.33461098528,
    -7.266906777907, -22.168753947427, -19.226185748038, -19.07873809894,
    -20.124189271194, -6.372670442342, -7.323575597202, -22.128286167332
  )
  got <- numeric(0)
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, growth = growth)
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      tref <- if (growth) x$tobs else x$tobs - 9L
      up <- .cd_upward(dates, 1L, x$tobs, tref, 10L, pars, toy$st, D, 30L)
      got <- c(got, up$loglik[1])
    }
  }
  expect_equal(got, old, tolerance = 1e-10)
})

test_that("the observation time defaults to the latest recorded date", {
  toy <- toy_structure()
  ll <- toy_linelist()
  latest <- max(unlist(lapply(ll, as.Date)), na.rm = TRUE)
  data <- as_epidist_chronodist_model(ll, toy$delays, max_delay = 6L)
  given <- as_epidist_chronodist_model(
    ll, toy$delays,
    max_delay = 6L, obs_time = as.Date(latest)
  )
  expect_identical(
    as.numeric(attr(data, "obs_time")), as.numeric(as.Date(latest))
  )
  expect_identical(data$cd_tobs, given$cd_tobs)
  expect_true("pmissonset" %in% .cd_dpar_spec(data)$dpars)
  # One observation time gives every row the same range of wrong dates,
  # from date_min to that time.
  n_err <- as.integer(latest - as.integer(attr(data, "date_min"))) + 1L
  expect_true(all(data$cd_win == n_err))
})

test_that("obs_time = Inf turns truncation off but keeps the window", {
  toy <- toy_structure()
  ll <- toy_linelist()
  data <- as_epidist_chronodist_model(ll, toy$delays, max_delay = 6L)
  inf <- as_epidist_chronodist_model(
    ll, toy$delays,
    max_delay = 6L, obs_time = Inf
  )
  expect_true(all(.cd_is_inf(inf$cd_tobs)))
  expect_identical(inf$cd_win, data$cd_win)
  expect_identical(inf$cd_tref, data$cd_tref)
  expect_identical(attr(inf, "obs_time"), attr(data, "obs_time"))
  # Per row: a column with `Inf` for some rows.
  ll$obs <- as.Date(c("2025-01-09", "2025-01-12", NA))
  ll$obs[3] <- as.Date(Inf)
  mixed <- as_epidist_chronodist_model(
    ll, toy$delays,
    max_delay = 6L, obs_time = "obs"
  )
  expect_identical(.cd_is_inf(mixed$cd_tobs), c(FALSE, FALSE, TRUE))
  # The window ends at the latest finite observation time, and each row's
  # range of wrong dates ends at its own.
  expect_identical(
    as.numeric(attr(mixed, "obs_time")), as.numeric(as.Date("2025-01-12"))
  )
  expect_identical(diff(mixed$cd_win[1:2]), 3L)
  expect_identical(mixed$cd_win[3], mixed$cd_win[2])
})

test_that("rows far from their observation time are flagged", {
  toy <- toy_structure()
  st <- toy$st
  D <- 4L
  reach <- max(st$depth) * (D - 1L)
  dates <- rbind(c(0L, 2L, NA, NA), c(0L, 2L, NA, NA), c(0L, 2L, 1L, NA))
  dates <- dates[, match(st$events, c("onset", "report", "hosp", "death"))]
  tobs <- c(2L + reach, 1L + reach, .cd_inf_time)
  far <- .cd_row_far(dates, rep(1L, 3), tobs, st, D)
  expect_gt(far[1], 0L)
  expect_identical(far[2], 0L)
  expect_gt(far[3], 0L)
  # Rows with the same pathway and recorded events share a key.
  expect_identical(far[1], .cd_row_far(
    dates[2, , drop = FALSE], 1L,
    .cd_inf_time, st, D
  ))
  expect_false(far[3] == far[1])
})

test_that("late roots are looked up for far rows and split near rows", {
  st <- toy_structure()$st
  D <- 4L
  reach <- max(st$depth) * (D - 1L)
  m <- .missing_date
  dates <- rbind(
    c(0L, 2L, m, m), c(0L, 2L, m, m), c(0L, 2L, m, m), c(0L, 2L, 1L, m)
  )
  dates <- dates[, match(st$events, c("onset", "report", "hosp", "death"))]
  tobs <- c(2L + reach, 3L, 3L, .cd_inf_time)
  ix <- .cd_row_index(
    dates, rep(1L, 4), tobs, st, D, 3L,
    split = c(FALSE, TRUE, FALSE, TRUE)
  )
  key <- .cd_row_pattern(dates, rep(1L, 4), st)
  expect_identical(ix$far > 0L, c(TRUE, FALSE, FALSE, TRUE))
  # A far row with a finite observation time and a near row that is split
  # look up their late roots. A row without truncation has none.
  expect_identical(ix$late, c(key[1:2], 0L, 0L))
})

test_that("near rows are split only where they sum the root day by day", {
  toy <- toy_structure()
  ll <- toy_linelist()
  late <- function(...) {
    cd_data <- as_epidist_chronodist_model(
      ll, toy$delays,
      max_delay = 6L, ...
    )
    ix <- .cd_data_index(cd_data)
    near <- ix$far == 0L
    expect_true(any(near))
    expect_length(ix$late, nrow(cd_data))
    return(ix$late[near] > 0L)
  }
  # A curve's weights depend on the calendar day, so it is always summed
  # day by day. Without one, the tables sum a window that starts before any
  # root the records reach.
  expect_true(all(late()))
  expect_false(any(late(primary = "uniform")))
  expect_true(all(late(primary = "uniform", date_min = as.Date("2025-01-01"))))
})
