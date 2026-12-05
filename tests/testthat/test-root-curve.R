test_that("the R likelihood with a root curve matches brute force", {
  toy <- toy_structure()
  D <- 5L
  nerr <- 20L
  set.seed(34)
  # The window starts 6 days before the anchor, so the grid runs past its
  # start and the root gets no mass there.
  tref <- -6L
  W <- 25L
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, real_time = rt)
    pars$lroot <- toy_lroot(W)
    for (entry in c(0L, 3L)) {
      if (!rt && entry > 0L) next
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[
          match(toy$st$events, c("onset", "report", "hosp", "death"))
        ]
        win <- x$tobs - tref + 1L
        up <- .cd_upward(
          dates, 1L, x$tobs, tref, win, pars, toy$st, D, nerr,
          entry = entry
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, x$tobs, tref, win, pars, toy$st, D, nerr,
            s = s, entry = entry
          )
          expect_equal(up$loglik[s], bf,
            tolerance = 1e-10,
            label = paste(case, rt, entry, s)
          )
        }
      }
    }
  }
})

test_that("a flat root curve gives the flat prior", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D)
  x <- toy_cases()$onset_missing
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  tref <- -40L
  win <- x$tobs - tref + 1L
  flat <- .cd_upward(dates, 1L, x$tobs, tref, win, pars, toy$st, D, 20L)
  pars$lroot <- matrix(-log(win), 2, win)
  curve <- .cd_upward(dates, 1L, x$tobs, tref, win, pars, toy$st, D, 20L)
  expect_equal(curve$loglik, flat$loglik, tolerance = 1e-12)
})

test_that("the root curve gives no mass before its window", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D)
  pars$lroot <- toy_lroot(8L)
  x <- toy_cases()$only_report
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  up <- .cd_upward(dates, 1L, x$tobs, -2L, x$tobs + 3L, pars, toy$st, D, 20L)
  root <- up$bel[[up$order[1]]]
  expect_true(all(root[, up$grid < -2L] == 0))
  expect_true(all(root[, up$grid >= -2L & up$grid <= 0L] > 0))
})
