test_that("the R likelihood matches brute-force enumeration", {
  toy <- toy_structure()
  D <- 5L
  nerr <- 20L
  for (rt in c(TRUE, FALSE)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_pars(D, real_time = rt, growth = growth)
      win <- if (growth) 15L else 1L
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[
          match(toy$st$events, c("onset", "report", "hosp", "death"))
        ]
        up <- .cd_upward(
          dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D, nerr
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D, nerr,
            s = s
          )
          expect_equal(up$loglik[s], bf,
            tolerance = 1e-8,
            label = paste(case, rt, growth, s)
          )
        }
      }
    }
  }
})

test_that("an implausible date is flagged as an error", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D, n = 1)
  pars$perror <- 0.05
  set.seed(1)
  pars <- lapply(pars, function(p) {
    if (is.list(p)) {
      return(lapply(p, function(m) {
        return(m[rep(1, 400), ])
      }))
    }
    return(rep(p, 400))
  })
  x <- toy_cases()$implausible
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  up <- .cd_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D, 20L)
  smp <- .cd_sample(dates, 1L, pars, toy$st, D, 20L, up)
  p_err <- colMeans(smp$error)
  names(p_err) <- toy$st$events
  expect_gt(p_err[["report"]], 0.9)
  expect_lt(p_err[["onset"]], 0.2)
  # sampled true dates respect the delays
  lag <- smp$true[, 3] - smp$true[, 1]
  expect_true(all(lag >= 0 & lag < D))
})
