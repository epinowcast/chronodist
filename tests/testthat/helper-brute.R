# Brute-force likelihood: enumerate every true date and every error
# indicator. Slow, so only for tiny grids. With an `entry` event the
# individual is in the line list only if that event happened by `tobs`, so
# an unrecorded entry event must have happened, and the likelihood is
# divided by the probability of entry by `tobs`.
brute_loglik <- function(dates, g, tobs, tref, win, pars, st, D, nerr, s = 1,
                         entry = 0L) {
  real_time <- !is.null(pars$pmiss)
  obs <- st$active[g, ] == 1L & !is.na(dates)
  depth <- st$depth[g]
  lo <- min(dates[obs]) - depth * D
  hi <- max(dates[obs]) + depth * D
  tc <- if (real_time) min(tobs, hi) else hi
  days <- lo:(tc + depth * D)
  tlim <- if (real_time) tobs else Inf
  nodes <- st$order[g, st$order[g, ] > 0]
  r <- nodes[1]
  combos <- expand.grid(rep(list(days), length(nodes)))
  names(combos) <- nodes
  combos <- combos[combos[[as.character(r)]] <= tc, , drop = FALSE]
  pe <- pars$perror[s]
  # one missingness probability per event, shared or not
  pm_e <- if (is.matrix(pars$pmiss)) {
    pars$pmiss[s, ]
  } else if (real_time) {
    rep(pars$pmiss[s], length(dates))
  }
  lik <- rep(1, nrow(combos))
  t_r <- combos[[as.character(r)]]
  if (is.null(pars$pgrowth)) {
    lik <- lik / win
  } else {
    rho <- pars$pgrowth[s]
    lik <- lik * exp(rho * (t_r - tref)) / sum(exp(-rho * (0:(win - 1))))
  }
  for (e in nodes[-1]) {
    gap <- combos[[as.character(e)]] -
      combos[[as.character(st$parent[g, e])]]
    pmf <- pars$pmf[[st$pdelay[g, e]]][s, ]
    f <- ifelse(gap >= 0 & gap < D, pmf[pmin(pmax(gap, 0), D - 1) + 1], 0)
    lik <- lik * f
  }
  for (e in nodes) {
    te <- combos[[as.character(e)]]
    pm <- if (real_time) pm_e[e] else NA
    if (obs[e]) {
      # sum over the error indicator
      p_obs <- 0
      for (err in c(FALSE, TRUE)) {
        p_obs <- p_obs + if (err) {
          pe / nerr
        } else {
          (1 - pe) * (te == dates[e])
        }
      }
      kept <- if (real_time) 1 - pm else 1
      lik <- lik * kept * p_obs * (te <= tlim)
    } else if (real_time) {
      lik <- lik * ifelse(te <= tlim, pm, as.numeric(e != entry))
    }
  }
  ll <- log(sum(lik))
  if (entry > 0L) {
    ll <- ll - brute_entry_lnorm(g, entry, pars, st, D, win, s)
  }
  return(ll)
}

# Probability the entry event happens within the root window, by
# enumerating every delay on the path from the root to the entry event.
brute_entry_lnorm <- function(g, entry, pars, st, D, win, s = 1) {
  ks <- integer(0)
  e <- entry
  while (st$parent[g, e] > 0L) {
    ks <- c(ks, st$pdelay[g, e])
    e <- st$parent[g, e]
  }
  if (length(ks) == 0) {
    return(0)
  }
  lags <- expand.grid(rep(list(0:(D - 1)), length(ks)))
  p <- rep(1, nrow(lags))
  for (j in seq_along(ks)) {
    p <- p * pars$pmf[[ks[j]]][s, lags[[j]] + 1]
  }
  total <- rowSums(lags)
  u <- 0:(win - 1)
  w <- if (is.null(pars$pgrowth)) {
    rep(1 / win, win)
  } else {
    exp(-pars$pgrowth[s] * u) / sum(exp(-pars$pgrowth[s] * u))
  }
  return(log(sum(w * vapply(u, function(x) sum(p[total <= x]), numeric(1)))))
}

# Brute-force likelihood with a latent outcome pathway: branch 1 or 2 is a
# known branch `bg[branch]`, branch 3 is a mixture over both with
# probability `pars$prob` of the first. With an entry event the
# normalisation is the mixture of each branch's probability of entry.
brute_branch_loglik <- function(dates, branch, bg, tobs, tref, win, pars, st,
                                D, nerr, s = 1, entry = 0L) {
  lnorm <- c(0, 0)
  if (entry > 0L) {
    lnorm <- vapply(
      bg, brute_entry_lnorm, numeric(1),
      entry = entry, pars = pars, st = st, D = D, win = win, s = s
    )
  }
  num <- vapply(seq_along(bg), function(b) {
    if (branch %in% c(1L, 2L) && b != branch) {
      return(-Inf)
    }
    return(brute_loglik(
      dates, bg[b], tobs, tref, win, pars, st, D, nerr,
      s = s, entry = entry
    ) + lnorm[b])
  }, numeric(1))
  p <- pars$prob[s]
  lw <- c(log(p), log1p(-p))
  lse <- function(x) {
    return(max(x) + log(sum(exp(x - max(x)))))
  }
  return(lse(lw + num) - lse(lw + lnorm))
}

# Two pathways sharing onset, report and hosp; only "dead" has a death.
toy_branch_structure <- function() {
  delays <- chronodist_delays(
    from = c("onset", "onset", "hosp"),
    to = c("report", "hosp", "death"),
    pathway = list(c("alive", "dead"), c("alive", "dead"), "dead"),
    family = c("lognormal", "gamma", "weibull"),
    name = c("a", "oh", "hd")
  )
  return(list(delays = delays, st = .delay_structure(delays)))
}

toy_structure <- function() {
  delays <- chronodist_delays(
    from = c("onset", "onset", "hosp"),
    to = c("report", "hosp", "death"),
    family = c("lognormal", "gamma", "weibull"),
    name = c("a", "oh", "hd")
  )
  return(list(delays = delays, st = .delay_structure(delays)))
}

toy_pars <- function(D, real_time = TRUE, growth = FALSE, n = 2) {
  pars <- list(
    pmf = list(
      .cd_pmf("lognormal", list(rep(0.8, n), rep(0.5, n)), D),
      .cd_pmf("gamma", list(rep(2, n), rep(2, n)), D),
      .cd_pmf("weibull", list(rep(2.5, n), rep(1.5, n)), D)
    ),
    perror = seq(0.05, 0.2, length.out = n),
    pmiss = if (real_time) seq(0.1, 0.3, length.out = n) else NULL,
    pgrowth = if (growth) seq(-0.05, 0.1, length.out = n) else NULL
  )
  return(pars)
}

# Individuals: dates of onset, report, hosp, death relative to the anchor.
toy_cases <- function() {
  return(list(
    all_observed = list(dates = c(0L, 2L, 3L, 6L), tobs = 12L),
    hosp_missing = list(dates = c(0L, 2L, NA, 5L), tobs = 12L),
    onset_missing = list(dates = c(NA, 1L, 0L, 4L), tobs = 12L),
    death_truncated = list(dates = c(0L, 1L, 2L, NA), tobs = 4L),
    only_report = list(dates = c(NA, 0L, NA, NA), tobs = 2L),
    implausible = list(dates = c(0L, 9L, 1L, 2L), tobs = 12L)
  ))
}

# Per-event missingness: draws by events, in onset, report, hosp, death
# order.
toy_pmiss_event <- function(n = 2) {
  return(cbind(
    seq(0.05, 0.1, length.out = n), seq(0.4, 0.5, length.out = n),
    seq(0.2, 0.3, length.out = n), seq(0.6, 0.7, length.out = n)
  ))
}
