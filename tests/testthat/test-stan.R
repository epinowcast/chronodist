skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

stan_cache <- new.env()

# Compile the Stan functions once and reuse them across tests.
stan_fns <- function(data) {
  if (is.null(stan_cache$fns)) {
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
    stan_cache$fns <- mod$functions
  }
  return(stan_cache$fns)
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
        pars$perror, if (rt) pars$pmiss else -1, 0, 0L,
        rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
        rows(toy$st$order),
        toy$st$depth, D, log(nerr)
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
    c(1L, 1L), c(1, 2),
    rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
    rows(toy$st$order), toy$st$depth, 1L, D, log(30), numeric(0)
  )
  # two rows with weights 1 and 2 give three times one individual
  up$loglik <- 3 * up$loglik
  expect_equal(lp, up$loglik, tolerance = 1e-6)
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
    1L, 10L, 0L, 1L, dates[1], dates[2], 1L, 1,
    rows(st$active), rows(st$parent), rows(st$pdelay), rows(st$order),
    st$depth, 1L, D, log(30), numeric(0)
  )
  expect_equal(lp, up$loglik, tolerance = 1e-6)
})

test_that("log_lik sums to the Stan lpmf of the data", {
  toy <- toy_structure()
  D <- 6L
  data <- as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    max_delay = D,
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
    d(1), d(2), d(3), d(4), data$cd_stratum, data$n,
    rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
    rows(toy$st$order), toy$st$depth, 1L, D,
    log(attr(data, "n_err_days")), numeric(0)
  )
  expect_equal(sum(ll), lp, tolerance = 1e-6)
})
