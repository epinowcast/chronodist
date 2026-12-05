#' Daily delay pmfs for a set of draws
#'
#' @param family Delay family name.
#' @param dpars A list of vectors of the delay's parameters, in family order.
#' @param D Maximum delay. The pmf covers `0` to `D - 1` days.
#' @param pgrowth Optional vector of growth rates for an exponential growth
#'   primary event distribution.
#' @return A matrix with one row per draw and `D` columns.
#' @keywords internal
.cd_pmf <- function(family, dpars, D, pgrowth = NULL) {
  fam <- .cd_r_family(family)
  return(t(vapply(seq_along(dpars[[1]]), function(i) {
    pcens_args <- c(
      list(
        x = 0:(D - 1), pdist = fam$pdist, pwindow = 1, swindow = 1,
        L = 0, D = D
      ),
      do.call(fam$native, lapply(dpars, `[`, i))
    )
    if (!is.null(pgrowth)) {
      pcens_args$dprimary <- primarycensored::dexpgrowth
      pcens_args$dprimary_args <- list(r = pgrowth[i])
    }
    return(do.call(primarycensored::dpcens, pcens_args))
  }, numeric(D))))
}

#' Upward pass of the `chronodist` likelihood for one individual
#'
#' An R version of the Stan likelihood on an extended daily grid, vectorised
#' over draws. Every node, leaves included, is convolved on the grid, which
#' makes it an independent check of the closed forms used in Stan. The
#' beliefs it returns are used to sample the true dates.
#'
#' @param dates Integer vector of recorded dates relative to the anchor,
#'   `NA` where unrecorded.
#' @param g Group index.
#' @param tobs,tref,win Observation time, growth reference time and root
#'   window, as in the prepared data.
#' @param pars A list with `pmf` (a list of draw by day matrices, one per
#'   delay), `perror`, `pmiss` (`NULL` when not in real time; a vector of
#'   draws, or a draw by event matrix for per-event missingness) and `pgrowth`
#'   (`NULL` without a growth prior).
#' @param st The tree structure from [.delay_structure()].
#' @param D Maximum delay.
#' @param nerr Number of days an erroneous date can take.
#' @param entry Index of the event that puts an individual in the line list,
#'   or `0` for the root. An unrecorded entry event must have happened by
#'   `tobs`. In real time the likelihood is divided by the probability that
#'   it has and that at least one date is recorded (see
#'   [.cd_cond_lnorm()]).
#' @return A list with the log-likelihood per draw, the log normalising
#'   constant it was divided by (see [.cd_cond_lnorm()]), the grid and the
#'   beliefs.
#' @keywords internal
.cd_upward <- function(dates, g, tobs, tref, win, pars, st, D, nerr,
                       entry = 0L) {
  n_s <- length(pars$perror)
  real_time <- !is.null(pars$pmiss)
  obs <- st$active[g, ] == 1L & !is.na(dates)
  depth <- st$depth[g]
  lo <- min(dates[obs]) - depth * D
  hi <- max(dates[obs]) + depth * D
  tc <- if (real_time) min(tobs, hi) else hi
  days <- lo:(tc + depth * D)
  n <- length(days)
  tlim <- if (real_time) tobs else Inf
  pe <- pars$perror
  pmiss <- .cd_pmiss_matrix(pars$pmiss, n_s, length(dates))
  evidence <- function(e) {
    kept <- if (real_time) 1 - pmiss[, e] else rep(1, n_s)
    if (obs[e]) {
      ev <- outer(kept * pe / nerr, as.numeric(days <= tlim))
      at <- which(days == dates[e])
      ev[, at] <- ev[, at] + kept * (1 - pe)
    } else if (real_time) {
      ev <- outer(pmiss[, e], as.numeric(days <= tlim)) +
        matrix(as.numeric(days > tlim & e != entry), n_s, n, byrow = TRUE)
    } else {
      ev <- matrix(1, n_s, n)
    }
    return(ev)
  }
  ord <- st$order[g, st$order[g, ] > 0]
  bel <- vector("list", length(dates))
  incoming <- lapply(seq_along(dates), function(e) {
    return(matrix(1, n_s, n))
  })
  for (e in rev(ord[-1])) {
    bel[[e]] <- evidence(e) * incoming[[e]]
    pmf <- pars$pmf[[st$pdelay[g, e]]]
    msg <- matrix(0, n_s, n)
    for (d in 0:(D - 1)) {
      if (d >= n) break
      idx <- seq_len(n - d)
      msg[, idx] <- msg[, idx] + pmf[, d + 1] * bel[[e]][, idx + d]
    }
    p <- st$parent[g, e]
    incoming[[p]] <- incoming[[p]] * msg
  }
  r <- ord[1]
  root_prior <- if (is.null(pars$pgrowth)) {
    matrix(1 / win, n_s, n)
  } else {
    rho <- pars$pgrowth
    lnorm <- vapply(rho, function(x) {
      return(log(sum(exp(-x * seq(0, win - 1)))))
    }, numeric(1))
    exp(outer(rho, days - tref) - lnorm)
  }
  root_prior[, days > tc] <- 0
  bel[[r]] <- evidence(r) * incoming[[r]] * root_prior
  lnorm <- .cd_cond_lnorm(pars, g, entry, st, D, win)
  return(list(
    loglik = log(rowSums(bel[[r]])) - lnorm, lnorm = lnorm,
    grid = days, bel = bel, order = ord,
    obs = obs
  ))
}

#' Log probability that an individual is in the line list
#'
#' The normalising constant of the likelihood of one individual. In real
#' time an individual is in the line list only if their entry event has
#' happened by the observation time and at least one of their dates is
#' recorded. Its probability is that of entry (see [.cd_entry_lnorm()])
#' less that of entry with nothing recorded (see [.cd_none_recorded()]).
#' Both average over the root prior, so they depend on the delays, the
#' missingness and the growth rate only, and are the same for every
#' individual in a stratum and pathway. Outside real time unrecorded dates
#' are missing at random, so the recorded pattern carries no information
#' and only entry is conditioned on.
#'
#' @inheritParams .cd_upward
#' @return The log probability for each draw.
#' @keywords internal
.cd_cond_lnorm <- function(pars, g, entry, st, D, win) {
  lentry <- .cd_entry_lnorm(pars, g, entry, st, D, win)
  if (is.null(pars$pmiss)) {
    return(lentry)
  }
  return(log(exp(lentry) - .cd_none_recorded(pars, g, entry, st, D, win)))
}

#' Probability of entry with no date recorded
#'
#' The upward pass of the likelihood with every date unrecorded, on days
#' before the observation time rather than on calendar days. Let `h_e(x)`
#' be the probability that nothing at or below event `e` is recorded, and
#' that the entry event has happened if it is there, given that `e` falls
#' `x` days before the observation time. An event that has happened is
#' unrecorded with probability `pmiss`, so `h_e(x)` is `pmiss` times the
#' messages from the children of `e` for `x >= 0`. After the observation
#' time nothing below `e` has happened, so `h_e(x)` is `0` if the entry
#' event is at or below `e` and `1` otherwise. Past `depth * (D - 1)` days
#' every event has happened and `h` at the root no longer changes.
#'
#' @inheritParams .cd_upward
#' @return The probability for each draw, averaged over the root falling
#'   `0` to `win - 1` days before the observation time.
#' @keywords internal
.cd_none_recorded <- function(pars, g, entry, st, D, win) {
  n_s <- length(pars$perror)
  pm <- .cd_pmiss_matrix(pars$pmiss, n_s, ncol(st$active))
  ord <- st$order[g, st$order[g, ] > 0]
  L <- min(win, st$depth[g] * (D - 1L) + 1L)
  h <- lapply(seq_len(ncol(st$active)), function(e) {
    return(matrix(pm[, e], n_s, L))
  })
  after <- as.numeric(seq_len(ncol(st$active)) != entry)
  for (e in rev(ord[-1])) {
    pmf <- pars$pmf[[st$pdelay[g, e]]]
    msg <- matrix(0, n_s, L)
    for (x in seq_len(L) - 1L) {
      d <- 0:min(x, D - 1L)
      msg[, x + 1] <- rowSums(pmf[, d + 1, drop = FALSE] *
        h[[e]][, x - d + 1, drop = FALSE]) +
        after[e] * (1 - rowSums(pmf[, d + 1, drop = FALSE]))
    }
    p <- st$parent[g, e]
    h[[p]] <- h[[p]] * msg
    after[p] <- after[p] * after[e]
  }
  u <- seq_len(win) - 1
  w <- if (is.null(pars$pgrowth)) {
    matrix(1 / win, n_s, win)
  } else {
    lw <- -outer(pars$pgrowth, u)
    exp(lw - log(rowSums(exp(lw))))
  }
  hr <- h[[ord[1]]]
  # Beyond the last computed day the root's h is constant.
  w_late <- rowSums(w[, -seq_len(L), drop = FALSE])
  return(rowSums(w[, seq_len(L), drop = FALSE] * hr) + w_late * hr[, L])
}

#' Log probability that the entry event has happened by the observation time
#'
#' An individual is in a line list defined by a later event, such as
#' hospital admission, only if that event happened by the observation time.
#' This is the probability of that, averaged over the root prior: the root
#' falls `u` days before the observation time with the prior's weight, and
#' the entry event follows by the sum of the delays on the path from the root
#' to it. It depends on the delays and the growth rate only, so it is the
#' same for every individual in a stratum and pathway.
#'
#' @inheritParams .cd_upward
#' @return The log probability for each draw, `0` when `entry` is `0` or the
#'   root.
#' @keywords internal
.cd_entry_lnorm <- function(pars, g, entry, st, D, win) {
  n_s <- length(pars$perror)
  ks <- .cd_entry_path(g, entry, st)
  if (length(ks) == 0) {
    return(rep(0, n_s))
  }
  u <- seq_len(win) - 1
  return(vapply(seq_len(n_s), function(s) {
    path <- 1
    for (k in ks) {
      path <- stats::convolve(path, rev(pars$pmf[[k]][s, ]), type = "open")
    }
    cdf <- cumsum(path)
    f <- cdf[pmin(u + 1, length(cdf))]
    f[u + 1 > length(cdf)] <- 1
    w <- if (is.null(pars$pgrowth)) {
      rep(1 / win, win)
    } else {
      lw <- -pars$pgrowth[s] * u
      exp(lw - log(sum(exp(lw))))
    }
    return(log(sum(w * f)))
  }, numeric(1)))
}

#' Delays on the path from the root to the entry event
#' @inheritParams .cd_upward
#' @return Delay indices, from the entry event up to the root.
#' @keywords internal
.cd_entry_path <- function(g, entry, st) {
  ks <- integer(0)
  e <- entry
  while (e > 0L && st$parent[g, e] > 0L) {
    ks <- c(ks, st$pdelay[g, e])
    e <- st$parent[g, e]
  }
  return(ks)
}

#' Missingness probabilities as a draw by event matrix
#'
#' @param pmiss `NULL`, a vector of draws shared by every event, or a draw by
#'   event matrix.
#' @param n_s Number of draws.
#' @param n_e Number of events.
#' @return `NULL` or a draw by event matrix.
#' @keywords internal
.cd_pmiss_matrix <- function(pmiss, n_s, n_e) {
  if (is.null(pmiss)) {
    return(NULL)
  }
  if (is.matrix(pmiss)) {
    return(pmiss[rep_len(seq_len(nrow(pmiss)), n_s), , drop = FALSE])
  }
  return(matrix(rep_len(pmiss, n_s), n_s, n_e))
}

#' Sample true dates and error indicators for one individual
#'
#' Forward filtering, backward sampling from the beliefs of [.cd_upward()].
#'
#' @inheritParams .cd_upward
#' @param up Output of [.cd_upward()].
#' @return A list of draw by event matrices: `true` (relative true dates,
#'   `NA` for events outside the group) and `error` (logical, `NA` where no
#'   date was recorded).
#' @keywords internal
.cd_sample <- function(dates, g, pars, st, D, nerr, up) {
  n_s <- length(pars$perror)
  n_e <- length(dates)
  days <- up$grid
  true <- matrix(NA_integer_, n_s, n_e)
  error <- matrix(NA, n_s, n_e)
  r <- up$order[1]
  pick <- function(w) {
    w[!is.finite(w)] <- 0
    if (sum(w) <= 0) {
      return(NA_integer_)
    }
    return(sample.int(length(w), 1, prob = w))
  }
  for (s in seq_len(n_s)) {
    true[s, r] <- days[pick(up$bel[[r]][s, ])]
    for (e in up$order[-1]) {
      tp <- true[s, st$parent[g, e]]
      pmf <- pars$pmf[[st$pdelay[g, e]]][s, ]
      idx <- match(tp + 0:(D - 1), days)
      ok <- !is.na(idx)
      w <- numeric(D)
      w[ok] <- pmf[ok] * up$bel[[e]][s, idx[ok]]
      true[s, e] <- tp + pick(w) - 1L
    }
  }
  pe <- pars$perror
  p_err_at_obs <- (pe / nerr) / ((1 - pe) + pe / nerr)
  for (e in which(up$obs)) {
    error[, e] <- true[, e] != dates[e] |
      stats::runif(n_s) < p_err_at_obs
  }
  return(list(true = true, error = error))
}
