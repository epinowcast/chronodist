# Brute-force likelihood: enumerate every true date and every error
# indicator. Slow, so only for tiny grids.
brute_loglik <- function(dates, g, tobs, tref, win, pars, st, D, nerr, s = 1) {
  real_time <- !is.null(pars$pmiss)
  obs <- st$active[g, ] == 1L & !is.na(dates)
  depth <- st$depth[g]
  lo <- min(dates[obs]) - depth * D
  hi <- max(dates[obs]) + depth * D
  tc <- if (real_time) min(tobs, hi) else hi
  grid <- lo:(tc + depth * D)
  tlim <- if (real_time) tobs else Inf
  nodes <- st$order[g, st$order[g, ] > 0]
  r <- nodes[1]
  combos <- expand.grid(rep(list(grid), length(nodes)))
  names(combos) <- nodes
  combos <- combos[combos[[as.character(r)]] <= tc, , drop = FALSE]
  pe <- pars$perror[s]
  pm <- if (real_time) pars$pmiss[s] else NA
  lik <- rep(1, nrow(combos))
  t_r <- combos[[as.character(r)]]
  if (is.null(pars$pgrowth)) {
    lik <- lik / win
  } else {
    rho <- pars$pgrowth[s]
    lik <- lik * exp(rho * (t_r - tref)) / sum(exp(-rho * (0:(win - 1))))
  }
  for (e in nodes[-1]) {
    lag <- combos[[as.character(e)]] -
      combos[[as.character(st$parent[g, e])]]
    pmf <- pars$pmf[[st$pdelay[g, e]]][s, ]
    f <- ifelse(lag >= 0 & lag < D, pmf[pmin(pmax(lag, 0), D - 1) + 1], 0)
    lik <- lik * f
  }
  for (e in nodes) {
    t <- combos[[as.character(e)]]
    if (obs[e]) {
      # sum over the error indicator
      p_obs <- 0
      for (err in c(FALSE, TRUE)) {
        p_obs <- p_obs + if (err) {
          pe / nerr
        } else {
          (1 - pe) * (t == dates[e])
        }
      }
      kept <- if (real_time) 1 - pm else 1
      lik <- lik * kept * p_obs * (t <= tlim)
    } else if (real_time) {
      lik <- lik * ifelse(t <= tlim, pm, 1)
    }
  }
  log(sum(lik))
}

toy_structure <- function() {
  delays <- chronodist:::chronodist_delays(
    from = c("onset", "onset", "hosp"),
    to = c("report", "hosp", "death"),
    family = c("lognormal", "gamma", "weibull"),
    name = c("a", "oh", "hd")
  )
  list(delays = delays, st = chronodist:::.delay_structure(delays))
}

toy_pars <- function(D, real_time = TRUE, growth = FALSE, n = 2) {
  pars <- list(
    pmf = list(
      chronodist:::.cd_pmf("lognormal", list(rep(0.8, n), rep(0.5, n)), D),
      chronodist:::.cd_pmf("gamma", list(rep(2, n), rep(2, n)), D),
      chronodist:::.cd_pmf("weibull", list(rep(2.5, n), rep(1.5, n)), D)
    ),
    perror = seq(0.05, 0.2, length.out = n),
    pmiss = if (real_time) seq(0.1, 0.3, length.out = n) else NULL,
    pgrowth = if (growth) seq(-0.05, 0.1, length.out = n) else NULL
  )
  pars
}

# Individuals: dates of onset, report, hosp, death relative to the anchor.
toy_cases <- function() {
  list(
    all_observed = list(dates = c(0L, 2L, 3L, 6L), tobs = 12L),
    hosp_missing = list(dates = c(0L, 2L, NA, 5L), tobs = 12L),
    onset_missing = list(dates = c(NA, 1L, 0L, 4L), tobs = 12L),
    death_truncated = list(dates = c(0L, 1L, 2L, NA), tobs = 4L),
    only_report = list(dates = c(NA, 0L, NA, NA), tobs = 2L),
    implausible = list(dates = c(0L, 9L, 1L, 2L), tobs = 12L)
  )
}
