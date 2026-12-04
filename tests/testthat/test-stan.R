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
    4L, 0.8, 0.5, 2, 2, 2.5, 1.5, pars$perror, pars$pmiss,
    1L, x$tobs, 0L, 1L, dates[1], dates[2], dates[3], dates[4],
    rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
        rows(toy$st$order),
    toy$st$depth, D, log(30), numeric(0)
  )
  expect_equal(lp, up$loglik, tolerance = 1e-6)
})
