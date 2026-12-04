toy_data <- function(real_time = TRUE, D = 6L) {
  toy <- toy_structure()
  return(as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    max_delay = D, real_time = real_time,
    obs_time = as.Date("2025-01-10")
  ))
}

test_that("log_lik is the R likelihood of each row times its count", {
  for (rt in c(TRUE, FALSE)) {
    data <- toy_data(real_time = rt)
    data$n <- c(1, 3, 2)
    prep <- mock_prep(data, toy_dpars(real_time = rt))
    fam <- prep$family
    st <- attr(data, "structure")
    D <- attr(data, "max_delay")
    nerr <- attr(data, "n_err_days")
    for (i in seq_len(nrow(data))) {
      ll <- fam$log_lik(i, prep)
      expect_length(ll, prep$ndraws)
      expect_true(all(is.finite(ll)))
      dp <- toy_dpars(real_time = rt)
      pars <- list(
        pmf = list(
          .cd_pmf("lognormal", list(dp$mu, dp$sigma), D),
          .cd_pmf("gamma", list(dp$muoh, dp$shapeoh), D),
          .cd_pmf("weibull", list(dp$muhd, dp$shapehd), D)
        ),
        perror = dp$perror, pmiss = dp$pmiss
      )
      dates <- unlist(data[i, paste0("cd_d", 1:4)], use.names = FALSE)
      dates[dates == .missing_date] <- NA
      up <- .cd_upward(
        dates, data$cd_pathway[i], data$cd_tobs[i], data$cd_tref[i],
        data$cd_win[i], pars, st, D, nerr
      )
      expect_equal(ll, data$n[i] * up$loglik, tolerance = 1e-10)
    }
  }
})

test_that("posterior_predict replicates the number of recorded dates", {
  data <- toy_data()
  ndraws <- 400
  dp <- toy_dpars(n = ndraws)
  set.seed(2)
  prep <- mock_prep(data, dp)
  fam <- prep$family
  for (i in seq_len(nrow(data))) {
    yrep <- fam$posterior_predict(i, prep)
    expect_length(yrep, ndraws)
    expect_true(all(yrep %in% 0:4))
  }
})

test_that("posterior_predict reflects missingness and truncation", {
  data <- toy_data(D = 5L)
  ndraws <- 2000
  dp <- toy_dpars(n = ndraws)
  # no errors, a fixed missingness probability
  dp$perror <- rep(1e-6, ndraws)
  dp$pmiss <- rep(0.3, ndraws)
  # the first individual is far from the observation time, so every event
  # has happened and each is recorded with probability 0.7
  set.seed(3)
  prep <- mock_prep(data, dp)
  yrep <- prep$family$posterior_predict(1, prep)
  expect_equal(mean(yrep), 4 * 0.7, tolerance = 0.05)
  # with the observation time on the first date, later events have not
  # happened, so fewer dates are recorded
  data$cd_tobs[1] <- 0L
  prep <- mock_prep(data, dp)
  yrep_trunc <- prep$family$posterior_predict(1, prep)
  expect_lt(mean(yrep_trunc), mean(yrep) - 1)
})

test_that("a retrospective fit replicates the recorded pattern", {
  data <- toy_data(real_time = FALSE)
  set.seed(4)
  prep <- mock_prep(data, toy_dpars(n = 50, real_time = FALSE))
  for (i in seq_len(nrow(data))) {
    expect_true(all(prep$family$posterior_predict(i, prep) == data$y[i]))
  }
})

test_that("log_lik and posterior_predict use per-event missingness", {
  toy <- toy_structure()
  D <- 5L
  data <- as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    max_delay = D, pmiss_by_event = TRUE,
    obs_time = as.Date("2025-01-10")
  )
  st <- attr(data, "structure")
  ndraws <- 2000
  dp <- toy_dpars(n = ndraws)
  dp$pmiss <- NULL
  dp$perror <- rep(1e-6, ndraws)
  pm <- c(0.1, 0.5, 0.2, 0.7)
  names(pm) <- .cd_pmiss_dpars(st$events)
  for (nm in names(pm)) dp[[nm]] <- rep(pm[[nm]], ndraws)
  prep <- mock_prep(data, dp)
  pars <- .cd_row_pars(prep, 1, prep$family$chronodist)
  expect_identical(dim(pars$pmiss), c(as.integer(ndraws), length(st$events)))
  expect_identical(unname(pars$pmiss[1, ]), unname(pm))
  dates <- unlist(data[1, paste0("cd_d", 1:4)], use.names = FALSE)
  dates[dates == .missing_date] <- NA
  up <- .cd_upward(
    dates, data$cd_pathway[1], data$cd_tobs[1], data$cd_tref[1],
    data$cd_win[1], pars, st, D, attr(data, "n_err_days")
  )
  expect_equal(
    prep$family$log_lik(1, prep), data$n[1] * up$loglik,
    tolerance = 1e-10
  )
  # every event of the first individual has happened, so each is recorded
  # with probability one minus its own missingness probability
  set.seed(5)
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
  set.seed(6)
  free <- .cd_replicate(dates, 1L, 1L, 0L, 1L, pars, st, D, 30L)
  entered <- .cd_replicate(
    dates, 1L, 1L, 0L, 1L, pars, st, D, 30L,
    entry = hosp
  )
  # without the entry condition admission is often after the observation
  # time, and with it every replicate has been admitted and recorded
  expect_lt(mean(!is.na(free[, hosp])), 0.9)
  expect_false(anyNA(entered[, hosp]))
  expect_true(all(entered[, hosp] <= 1L))
})

test_that("posterior_predict samples a latent outcome branch", {
  toy <- toy_branch_structure()
  st <- toy$st
  D <- 6L
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-01", "2025-01-01")),
    report = as.Date(NA), hosp = as.Date(NA),
    death = as.Date(c("2025-01-05", NA, NA)),
    grp = c(NA, NA, "alive"), stringsAsFactors = FALSE
  )
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    pathway = "grp", max_delay = D, obs_time = as.Date("2025-02-10"),
    branches = c("dead", "alive"), pmiss_by_event = TRUE
  )
  ndraws <- 4000
  dp <- toy_dpars(n = ndraws)
  dp$pmiss <- NULL
  dp$perror <- rep(1e-6, ndraws)
  pm <- c(onset = 1e-6, report = 1e-6, hosp = 1e-6, death = 0.5)
  for (e in st$events) {
    dp[[.cd_pmiss_dpars(e)]] <- rep(pm[[e]], ndraws)
  }
  dp$prob <- rep(0.3, ndraws)
  prep <- mock_prep(data, dp)
  # long after onset every event has happened. Only a death can be missing,
  # with probability 0.5, so the alive branch always gives three dates and
  # the dead branch three or four
  set.seed(7)
  expect_true(all(prep$family$posterior_predict(1, prep) %in% 3:4))
  expect_true(all(prep$family$posterior_predict(3, prep) == 3L))
  # an unrecorded death leaves the dead branch with posterior probability
  # 0.3 * 0.5 / (0.3 * 0.5 + 0.7), and half of its replicates record it
  latent <- prep$family$posterior_predict(2, prep)
  p_dead <- 0.15 / 0.85
  expect_lt(abs(mean(latent == 4L) - p_dead / 2), 0.02)
})
