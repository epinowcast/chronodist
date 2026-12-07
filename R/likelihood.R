#' Name of the primary event distribution within a day
#'
#' The name in `epidist`'s primary event registry (see
#' [epidist::epidist_primary()]). A root curve is uniform within each day.
#' @param data A `chronodist` model data set.
#' @return `"expgrowth"` or `"uniform"`.
#' @keywords internal
.cd_primary_name <- function(data) {
  if (identical(attr(data, "primary"), "expgrowth")) {
    return("expgrowth")
  }
  return("uniform")
}

#' The primary event distribution within a day, with its arguments
#'
#' @param growth Growth rates of an exponential growth primary event
#'   distribution, or `NULL` for a uniform one.
#' @return The entry of [epidist::epidist_primary()], with `values`, its
#'   arguments as a named list.
#' @keywords internal
.cd_primary <- function(growth = NULL) {
  growing <- !is.null(growth)
  primary <- epidist::epidist_primary(if (growing) "expgrowth" else "uniform")
  values <- if (growing) list(growth) else list()
  primary$values <- stats::setNames(values, primary$args)
  return(primary)
}

#' Daily delay pmfs for a set of draws
#'
#' @param family Delay family name.
#' @param dpars A list of vectors of the delay's parameters, in family order.
#' @param D Maximum delay. The pmf covers `0` to `D - 1` days.
#' @param width Number of days returned. Days from `D` on are zero.
#' @param pgrowth Optional vector of growth rates for an exponential growth
#'   primary event distribution.
#' @return A matrix with one row per draw and `width` columns.
#' @keywords internal
.cd_pmf <- function(family, dpars, D, width = D, pgrowth = NULL) {
  each <- function(x) rep(x, each = D)
  primary <- .cd_primary(pgrowth)
  n <- length(dpars[[1]])
  delay_dist <- epidist::epidist_family_dist(family)
  pmf <- do.call(primarycensored::dpcens, c(
    list(
      x = rep(0:(D - 1), n), pdist = delay_dist$p, pwindow = 1,
      swindow = 1, L = 0, D = D, dprimary = primary$ddist,
      primary_args = lapply(primary$values, each)
    ),
    lapply(delay_dist$args(stats::setNames(dpars, delay_dist$dpars)), each)
  ))
  pmf <- matrix(pmf, nrow = n, ncol = D, byrow = TRUE)
  return(cbind(pmf, matrix(0, n, width - D)))
}

#' Upward pass of the `chronodist` likelihood for one individual
#'
#' An R version of the Stan likelihood on a daily grid that spans the whole
#' root window, vectorised over draws. Every node, leaves included, is
#' convolved on the grid, which makes it an independent check of the closed
#' forms used in Stan. The beliefs it returns are used to sample the true
#' dates.
#'
#' @param dates Integer vector of recorded dates relative to the anchor,
#'   `NA` where unrecorded.
#' @param g Group index.
#' @param tobs,tref,win Observation time, first day of the root window and
#'   number of days in it, as in the prepared data. `tobs` is `Inf`, or at
#'   least `.cd_inf_time`, for no truncation. A wrong date is uniform over
#'   the `win` days of the window.
#' @param pars A list with `pmf` (a list of draw by day matrices, one per
#'   delay), `perror` and `pmiss` (each a vector of draws, or a draw by
#'   event matrix when they differ by event), `pgrowth`
#'   (`NULL` without a growth prior) and `lroot` (`NULL` without a root
#'   curve; otherwise a draw by day matrix of the log root prior over the
#'   root window, normalised over it).
#' @param st The tree structure from [.cd_delay_structure()].
#' @param D Maximum delay, one for every delay or one per delay. Each pmf in
#'   `pars` covers the largest.
#' @param entry Index of the event that puts an individual in the line list,
#'   or `0` for the root. An unrecorded entry event must have happened by
#'   `tobs`. The likelihood is divided by the probability that it has and
#'   that at least one date is recorded (see [.cd_cond_lnorm()]).
#' @return A list with the log-likelihood per draw, the log normalising
#'   constant it was divided by (see [.cd_cond_lnorm()]), the grid and the
#'   beliefs.
#' @keywords internal
.cd_upward <- function(dates, g, tobs, tref, win, pars, st, D, entry = 0L) {
  n_s <- NROW(pars$perror)
  obs <- st$active[g, ] == 1L & !is.na(dates)
  D <- .cd_limits(D, st)
  span <- .cd_path_limit(st, D)[g]
  # The root can fall on any day of its window, up to the observation time.
  # A wrong date lets it fall far from every record.
  tc <- min(tref + win - 1L, tobs)
  lo <- min(tref, min(dates[obs]) - span)
  days <- lo:(max(tc, max(dates[obs])) + span)
  n <- length(days)
  pe <- .cd_event_matrix(pars$perror, n_s, length(dates))
  pmiss <- .cd_event_matrix(pars$pmiss, n_s, length(dates))
  evidence <- function(e) {
    kept <- 1 - pmiss[, e]
    if (obs[e]) {
      ev <- outer(kept * pe[, e] / win, as.numeric(days <= tobs))
      at <- which(days == dates[e])
      ev[, at] <- ev[, at] + kept * (1 - pe[, e])
    } else {
      ev <- outer(pmiss[, e], as.numeric(days <= tobs)) +
        matrix(as.numeric(days > tobs & e != entry), n_s, n, byrow = TRUE)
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
    k <- st$pdelay[g, e]
    pmf <- pars$pmf[[k]]
    msg <- matrix(0, n_s, n)
    for (d in 0:(D[k] - 1)) {
      if (d >= n) break
      idx <- seq_len(n - d)
      msg[, idx] <- msg[, idx] + pmf[, d + 1] * bel[[e]][, idx + d]
    }
    p <- st$parent[g, e]
    incoming[[p]] <- incoming[[p]] * msg
  }
  r <- ord[1]
  root_prior <- .cd_root_weight(days, tref, win, pars)
  root_prior[, days > tc] <- 0
  bel[[r]] <- evidence(r) * incoming[[r]] * root_prior
  lnorm <- .cd_cond_lnorm(pars, g, entry, st, D, win, tobs)
  return(list(
    loglik = log(rowSums(bel[[r]])) - lnorm, lnorm = lnorm,
    grid = days, bel = bel, order = ord,
    obs = obs
  ))
}

#' Weight of the root prior on given days
#'
#' The root prior is flat over the root window, grows at rate `pgrowth`
#' towards its last day, or follows the root curve `lroot`, the log prior of
#' each day of the window. It is zero outside the window.
#'
#' @inheritParams .cd_upward
#' @param t Days relative to the anchor.
#' @return A draw by day matrix of prior probabilities.
#' @keywords internal
.cd_root_weight <- function(t, tref, win, pars) {
  n_s <- NROW(pars$perror)
  at <- t - tref + 1L
  inside <- at >= 1L & at <= win
  out <- matrix(0, n_s, length(t))
  if (!is.null(pars$lroot)) {
    out[, inside] <- exp(pars$lroot[, at[inside], drop = FALSE])
  } else if (is.null(pars$pgrowth)) {
    out[, inside] <- 1 / win
  } else {
    rho <- pars$pgrowth
    out[, inside] <- exp(
      outer(rho, at[inside] - win) - .cd_root_lnorm(rho, win)
    )
  }
  return(out)
}

#' Log probability that an individual is in the line list
#'
#' The normalising constant of the likelihood of one individual. An
#' individual is in the line list only if their entry event has happened by
#' the observation time and at least one of their dates is recorded. Its
#' probability is that of entry (see [.cd_entry_lnorm()]) less that of
#' entry with nothing recorded (see [.cd_none_recorded()]). Both average
#' over the root prior, so they depend on the delays, the missingness and
#' the growth rate only, and are the same for every individual in a stratum
#' and pathway. Without truncation every event has happened, so the
#' probability is that of at least one recorded date.
#'
#' @inheritParams .cd_upward
#' @return The log probability for each draw.
#' @keywords internal
.cd_cond_lnorm <- function(pars, g, entry, st, D, win, tobs) {
  if (.cd_is_inf(tobs)) {
    n_s <- NROW(pars$perror)
    pm <- .cd_event_matrix(pars$pmiss, n_s, ncol(st$active))
    on <- st$active[g, ] == 1L
    return(log1p(-apply(pm[, on, drop = FALSE], 1, prod)))
  }
  lentry <- .cd_entry_lnorm(pars, g, entry, st, D, win)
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
#' event is at or below `e` and `1` otherwise. Past the longest path of
#' maximum delays less one day every event has happened, and `h` at the root
#' no longer changes.
#'
#' @inheritParams .cd_upward
#' @return The probability for each draw, averaged over the root falling
#'   `0` to `win - 1` days before the observation time.
#' @keywords internal
.cd_none_recorded <- function(pars, g, entry, st, D, win) {
  n_s <- NROW(pars$perror)
  pm <- .cd_event_matrix(pars$pmiss, n_s, ncol(st$active))
  ord <- st$order[g, st$order[g, ] > 0]
  D <- .cd_limits(D, st)
  L <- min(win, .cd_reach(st, D)[g] + 1L)
  h <- lapply(seq_len(ncol(st$active)), function(e) {
    return(matrix(pm[, e], n_s, L))
  })
  after <- as.numeric(seq_len(ncol(st$active)) != entry)
  for (e in rev(ord[-1])) {
    k <- st$pdelay[g, e]
    pmf <- pars$pmf[[k]]
    msg <- matrix(0, n_s, L)
    for (x in seq_len(L) - 1L) {
      d <- 0:min(x, D[k] - 1L)
      msg[, x + 1] <- rowSums(pmf[, d + 1, drop = FALSE] *
        h[[e]][, x - d + 1, drop = FALSE]) +
        after[e] * (1 - rowSums(pmf[, d + 1, drop = FALSE]))
    }
    p <- st$parent[g, e]
    h[[p]] <- h[[p]] * msg
    after[p] <- after[p] * after[e]
  }
  # The root falls `0` to `win - 1` days before the end of its window.
  w <- .cd_root_weight(win - seq_len(win), 0L, win, pars)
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
  n_s <- NROW(pars$perror)
  ks <- .cd_entry_path(g, entry, st)
  # The root falls `0` to `win - 1` days before the end of its window.
  w_all <- .cd_root_weight(win - seq_len(win), 0L, win, pars)
  if (length(ks) == 0) {
    # Only a root curve can give the days up to the observation time less
    # than full mass.
    if (is.null(pars$lroot)) {
      return(rep(0, n_s))
    }
    return(log(rowSums(w_all)))
  }
  path <- matrix(1, n_s, 1L)
  for (k in ks) {
    path <- .cd_conv_pmf(path, pars$pmf[[k]])
  }
  f <- .cd_lookup(.cd_row_cumsum(path), seq_len(win) - 1L, cdf = TRUE)
  return(log(rowSums(w_all * f)))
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

#' Error or missingness probabilities as a draw by event matrix
#'
#' @param x A vector of draws shared by every event, or a draw by event
#'   matrix.
#' @param n_s Number of draws.
#' @param n_e Number of events.
#' @return A draw by event matrix.
#' @keywords internal
.cd_event_matrix <- function(x, n_s, n_e) {
  if (is.matrix(x)) {
    return(x[rep_len(seq_len(nrow(x)), n_s), , drop = FALSE])
  }
  return(matrix(rep_len(x, n_s), n_s, n_e))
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
.cd_sample <- function(dates, g, pars, st, D, win, up) {
  n_s <- NROW(pars$perror)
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
      idx <- match(tp + seq_along(pmf) - 1L, days)
      ok <- !is.na(idx)
      w <- numeric(length(pmf))
      w[ok] <- pmf[ok] * up$bel[[e]][s, idx[ok]]
      true[s, e] <- tp + pick(w) - 1L
    }
  }
  pe <- .cd_event_matrix(pars$perror, n_s, n_e)
  p_err_at_obs <- (pe / win) / ((1 - pe) + pe / win)
  for (e in which(up$obs)) {
    error[, e] <- true[, e] != dates[e] |
      stats::runif(n_s) < p_err_at_obs[, e]
  }
  return(list(true = true, error = error))
}
