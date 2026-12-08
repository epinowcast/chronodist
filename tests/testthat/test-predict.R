toy_data <- function(censored = TRUE, D = 6L) {
  toy <- toy_structure()
  return(as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    max_delay = D, obs_date = if (censored) as.Date("2025-01-10") else Inf,
    primary = "uniform"
  ))
}

test_that("log_lik is the R likelihood of each row times its count", {
  for (rt in c(TRUE, FALSE)) {
    data <- toy_data(censored = rt)
    data$n <- c(1, 3, 2)
    prep <- mock_prep(data, toy_dpars())
    fam <- prep$family
    st <- attr(data, "structure")
    D <- max(attr(data, "max_delay"))
    for (i in seq_len(nrow(data))) {
      ll <- fam$log_lik(i, prep)
      expect_length(ll, prep$ndraws)
      expect_true(all(is.finite(ll)))
      dp <- toy_dpars()
      pars <- list(
        pmf = list(
          .cd_pmf("lognormal", list(dp$mu, dp$sigma), D),
          .cd_pmf("gamma", list(dp$muoh, dp$shapeoh), D),
          .cd_pmf("weibull", list(dp$muhd, dp$shapehd), D)
        ),
        perror = dp$perror, pmiss = dp$pmiss
      )
      dates <- unlist(
        as.data.frame(data)[i, paste0("cd_d", 1:4)],
        use.names = FALSE
      )
      dates[dates == .cd_missing_date] <- NA
      up <- .cd_upward(
        dates, data$cd_pathway[i], data$cd_tobs[i], data$cd_tref[i],
        data$cd_win[i], pars, st, D,
        ewin = data$cd_ewin[i]
      )
      expect_equal(ll, data$n[i] * up$loglik, tolerance = 1e-10)
    }
  }
})

test_that("posterior_predict replicates the number of recorded dates", {
  data <- toy_data()
  ndraws <- 400
  dp <- toy_dpars(n = ndraws)
  withr::local_seed(2)
  prep <- mock_prep(data, dp)
  fam <- prep$family
  for (i in seq_len(nrow(data))) {
    yrep <- fam$posterior_predict(i, prep)
    expect_length(yrep, ndraws)
    expect_true(all(yrep %in% 1:4))
  }
})

test_that("posterior_epred is the mean number of recorded dates", {
  data <- toy_data()
  ndraws <- 50
  withr::local_seed(4)
  prep <- mock_prep(data, toy_dpars(n = ndraws))
  epred <- prep$family$posterior_epred(prep)
  expect_identical(dim(epred), c(as.integer(ndraws), nrow(data)))
  expect_true(all(epred >= 1 & epred <= 4))
  expect_false(all(epred == round(epred)))
})

test_that("posterior_epred matches the mean of many replicates", {
  mc_epred <- function(prep, i, copies) {
    rw <- .cd_prep_row(i, prep)
    reps <- .cd_replicate(
      rw$dates, rw$g, rw$tobs, rw$tref, rw$win, rw$pars,
      rw$info$structure, rw$info$max_delay,
      entry = rw$entry, copies = copies, ewin = rw$ewin
    )
    return(rowMeans(matrix(rowSums(!is.na(reps)), nrow = prep$ndraws)))
  }
  for (censored in c(TRUE, FALSE)) {
    data <- toy_data(censored = censored, D = 5L)
    withr::local_seed(6)
    prep <- mock_prep(data, toy_dpars(n = 4))
    epred <- prep$family$posterior_epred(prep)
    for (i in seq_len(nrow(data))) {
      expect_equal(
        epred[, i], mc_epred(prep, i, 4000L),
        tolerance = 0.03, info = paste(censored, i)
      )
    }
  }
})

test_that("posterior_epred with an entry event averages replicates", {
  toy <- toy_structure()
  data <- as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"),
    entry = "hosp", primary = "uniform"
  )
  data <- data[!is.na(toy_linelist()$hosp), ]
  ndraws <- 4
  withr::local_seed(8)
  prep <- mock_prep(data, toy_dpars(n = ndraws))
  epred <- prep$family$posterior_epred(prep)
  expect_identical(dim(epred), c(as.integer(ndraws), nrow(data)))
  for (i in seq_len(nrow(data))) {
    yrep <- vapply(seq_len(200), function(j) {
      return(prep$family$posterior_predict(i, prep))
    }, numeric(ndraws))
    expect_equal(epred[, i], rowMeans(yrep), tolerance = 0.1)
  }
})

test_that("posterior_predict reflects missingness and censoring", {
  data <- toy_data(D = 5L)
  ndraws <- 2000
  dp <- toy_dpars(n = ndraws)
  # no errors, a fixed missingness probability
  dp$perror <- rep(1e-6, ndraws)
  dp$pmiss <- rep(0.3, ndraws)
  # the first individual is far from the observation time, so every event
  # has happened and each is recorded with probability 0.7
  withr::local_seed(3)
  prep <- mock_prep(data, dp)
  yrep <- prep$family$posterior_predict(1, prep)
  expect_equal(mean(yrep), 4 * 0.7, tolerance = 0.05)
  # with the observation time on the first date, later events have not
  # happened, so fewer dates are recorded
  data$cd_tobs[1] <- 0L
  prep <- mock_prep(data, dp)
  yrep_censored <- prep$family$posterior_predict(1, prep)
  expect_lt(mean(yrep_censored), mean(yrep) - 1)
})

test_that("without censoring every event is replicated as happened", {
  data <- toy_data(censored = FALSE, D = 5L)
  ndraws <- 2000
  dp <- toy_dpars(n = ndraws)
  dp$perror <- rep(1e-6, ndraws)
  dp$pmiss <- rep(0.3, ndraws)
  withr::local_seed(4)
  prep <- mock_prep(data, dp)
  yrep <- prep$family$posterior_predict(1, prep)
  # Each of four events is recorded with probability 0.7, given at least one.
  expect_equal(mean(yrep), 4 * 0.7 / (1 - 0.3^4), tolerance = 0.05)
})

test_that("log_lik and posterior_predict use per-event missingness", {
  toy <- toy_structure()
  D <- 5L
  data <- as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    max_delay = D,
    obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  st <- attr(data, "structure")
  ndraws <- 2000
  dp <- toy_dpars(n = ndraws)
  dp$pmiss <- rep(0.3, ndraws)
  dp$perror <- rep(1e-6, ndraws)
  # Each event's missingness is the shared one moved by its offset.
  pm <- c(0.1, 0.5, 0.2, 0.7)
  names(pm) <- .cd_offset_dpars(st$events)$pmiss
  for (nm in names(pm)) {
    dp[[nm]] <- rep(stats::qlogis(pm[[nm]]) - stats::qlogis(0.3), ndraws)
  }
  prep <- mock_prep(data, dp)
  pars <- .cd_row_pars(prep, 1)
  expect_identical(dim(pars$pmiss), c(as.integer(ndraws), length(st$events)))
  expect_equal(unname(pars$pmiss[1, ]), unname(pm), tolerance = 1e-12)
  # Error offsets that are not given are zero, so perror is shared.
  expect_null(dim(pars$perror))
  dates <- unlist(
    as.data.frame(data)[1, paste0("cd_d", 1:4)],
    use.names = FALSE
  )
  dates[dates == .cd_missing_date] <- NA
  up <- .cd_upward(
    dates, data$cd_pathway[1], data$cd_tobs[1], data$cd_tref[1],
    data$cd_win[1], pars, st, D,
    ewin = data$cd_ewin[1]
  )
  expect_equal(
    prep$family$log_lik(1, prep), data$n[1] * up$loglik,
    tolerance = 1e-10
  )
  # every event of the first individual has happened, so each is recorded
  # with probability one minus its own missingness probability
  withr::local_seed(5)
  yrep <- prep$family$posterior_predict(1, prep)
  expect_equal(mean(yrep), sum(1 - pm), tolerance = 0.05)
})

test_that("replicates have entered the line list by the observation time", {
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  ndraws <- 1000
  pars <- toy_pars(D, n = ndraws)
  pars$perror <- rep(1e-6, ndraws)
  pars$pmiss <- rep(1e-6, ndraws)
  ev <- c("onset", "report", "hosp", "death")
  dates <- c(0L, NA, NA, NA)[match(st$events, ev)]
  hosp <- match("hosp", st$events)
  withr::local_seed(6)
  free <- .cd_replicate(dates, 1L, 1L, 0L, 1L, pars, st, D)
  entered <- .cd_replicate(
    dates, 1L, 1L, 0L, 1L, pars, st, D,
    entry = hosp
  )
  # without the entry condition admission is often after the observation
  # time, and with it every replicate has been admitted and recorded
  expect_lt(mean(!is.na(free[, hosp])), 0.9)
  expect_false(anyNA(entered[, hosp]))
  expect_true(all(entered[, hosp] <= 1L))
})

test_that("replicates have at least one recorded date", {
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  ndraws <- 4000
  pars <- toy_pars(D, n = ndraws)
  pars$perror <- rep(1e-6, ndraws)
  pars$pmiss <- rep(0.8, ndraws)
  ev <- c("onset", "report", "hosp", "death")
  dates <- c(0L, NA, NA, NA)[match(st$events, ev)]
  withr::local_seed(7)
  # far from the observation time every event has happened, so the number
  # recorded is binomial given that it is at least one
  rep_dates <- .cd_replicate(dates, 1L, 100L, 0L, 1L, pars, st, D)
  n_rec <- rowSums(!is.na(rep_dates))
  expect_true(all(n_rec >= 1))
  expect_equal(mean(n_rec), 4 * 0.2 / (1 - 0.8^4), tolerance = 0.05)
})

test_that("depth-two replicates are censored at the observation time", {
  toy <- toy_structure()
  st <- toy$st
  D <- 6L
  ndraws <- 500
  pars <- toy_pars(D, n = ndraws)
  pars$perror <- rep(0.9, ndraws)
  pars$pmiss <- rep(1e-6, ndraws)
  ev <- c("onset", "report", "hosp", "death")
  dates <- c(0L, NA, NA, NA)[match(st$events, ev)]
  tobs <- 3L * D + 1L
  withr::local_seed(8)
  rep_dates <- .cd_replicate(dates, 1L, tobs, 0L, 1L, pars, st, D)
  expect_lte(max(rep_dates, na.rm = TRUE), tobs)
})

test_that(".cd_info() reads the settings from data and from the family", {
  data <- toy_data()
  prep <- mock_prep(data, toy_dpars())
  info <- .cd_info(data)
  expect_named(info, intersect(.cd_attrs(), names(attributes(data))))
  same <- setdiff(names(info), "delays")
  expect_identical(.cd_info(prep)[same], info[same])
  # The delays of the family carry the fitted families, so they win.
  attr(data, "delays")$family <- NULL
  expect_identical(.cd_info(data, prep)$delays, .cd_info(prep)$delays)
  expect_identical(prep$family$chronodist$spec, .cd_dpar_spec(
    .cd_set_attrs(data, .cd_info(data, prep))
  ))
  expect_error(.cd_info(list(family = list())), "no settings")
})

test_that(".cd_set_attrs() keeps existing attributes only when asked", {
  x <- structure(list(), a = 1)
  expect_identical(attr(.cd_set_attrs(x, list(a = 2, b = 3)), "a"), 2)
  kept <- .cd_set_attrs(x, list(a = 2, b = 3), overwrite = FALSE)
  expect_identical(attributes(kept)[c("a", "b")], list(a = 1, b = 3))
})

test_that("the brms row methods keep no state in the namespace", {
  expect_false(exists(".cd_cache_env", asNamespace("chronodist")))
  expect_false(exists(".cd_brms_cache", asNamespace("chronodist")))
})

test_that("row methods give the same values with a shared or fresh cache", {
  data <- toy_data()
  data$n <- c(1, 3, 2)
  dp <- toy_dpars(n = 5)
  prep <- mock_prep(data, dp)
  rows <- seq_len(nrow(data))
  predict_rows <- function(p) {
    withr::local_seed(11)
    return(lapply(rows, p$family$posterior_predict, prep = p))
  }
  shared_ll <- lapply(rows, prep$family$log_lik, prep = prep)
  fresh_ll <- lapply(rows, function(i) {
    p <- mock_prep(data, dp)
    return(p$family$log_lik(i, p))
  })
  expect_identical(shared_ll, fresh_ll)
  # The cache is empty between calls, so a call does not depend on the last.
  expect_identical(predict_rows(prep), predict_rows(prep))
  expect_identical(predict_rows(prep), predict_rows(mock_prep(data, dp)))
})

test_that("repeated calls neither leak state nor reuse another prep", {
  data <- toy_data()
  data$n <- c(1, 3, 2)
  rows <- seq_len(nrow(data))
  prep_a <- mock_prep(data, toy_dpars(n = 3))
  dp_b <- toy_dpars(n = 3)
  dp_b$mu <- dp_b$mu + 0.3
  prep_b <- mock_prep(data, dp_b)
  run <- function(p) {
    return(lapply(rows, p$family$log_lik, prep = p))
  }
  first <- run(prep_a)
  other <- run(prep_b)
  expect_identical(run(prep_a), first)
  expect_false(identical(other, first))
  expect_identical(run(prep_b), other)
  # Nothing is kept once the last row has been done.
  cache <- .cd_brms_cache_of(prep_a)
  expect_length(ls(cache, all.names = TRUE), 0L)
  prep_a$family$posterior_epred(prep_a)
  expect_length(ls(cache, all.names = TRUE), 0L)
})
