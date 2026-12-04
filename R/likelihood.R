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
#'   `tobs`, and the likelihood is divided by the probability that it has
#'   (see [.cd_entry_lnorm()]).
#' @return A list with the log-likelihood per draw, the grid and the beliefs.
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
  entry_lnorm <- .cd_entry_lnorm(pars, g, entry, st, D, win)
  return(list(
    loglik = log(rowSums(bel[[r]])) - entry_lnorm, lnorm = entry_lnorm,
    grid = days, bel = bel, order = ord, obs = obs
  ))
}

#' Log-likelihood of one individual, with a latent outcome pathway
#'
#' With `branch` 0 the pathway `g` is known and this is [.cd_upward()]. With
#' `branch` 1 or 2 the individual is known to follow outcome branch
#' `bg[branch]`, which has probability `pars$prob` for the first branch and
#' `1 - pars$prob` for the second, as in `cfrnow`. With `branch` 3 the
#' outcome is not yet known and the likelihood sums over both branches.
#' With an entry event, the normalisation is the probability of entry
#' averaged over the branches.
#'
#' @inheritParams .cd_upward
#' @param branch 0 for a known pathway outside the branches, 1 or 2 for a
#'   known branch, 3 for an unresolved one.
#' @param bg Pathway indices of the two branches.
#' @return The log-likelihood for each draw.
#' @keywords internal
.cd_loglik <- function(dates, g, branch, bg, tobs, tref, win, pars, st, D,
                       nerr, entry = 0L) {
  if (branch == 0L) {
    return(.cd_upward(
      dates, g, tobs, tref, win, pars, st, D, nerr,
      entry = entry
    )$loglik)
  }
  br <- .cd_branch_upward(
    dates, branch, bg, tobs, tref, win, pars, st, D, nerr, entry
  )
  return(.cd_branch_weights(br, pars$prob)$loglik)
}

#' Upward passes for each outcome branch an individual may follow
#' @inheritParams .cd_loglik
#' @return A list with `ups`, one [.cd_upward()] result per branch (`NULL`
#'   for a branch the individual is known not to follow), and `lnorm`, a
#'   draw by branch matrix of each branch's log probability of entry.
#' @keywords internal
.cd_branch_upward <- function(dates, branch, bg, tobs, tref, win, pars, st,
                              D, nerr, entry) {
  ups <- lapply(1:2, function(b) {
    if (branch %in% 1:2 && b != branch) {
      return(NULL)
    }
    return(.cd_upward(
      dates, bg[b], tobs, tref, win, pars, st, D, nerr,
      entry = entry
    ))
  })
  lnorm <- vapply(bg, function(g) {
    return(.cd_entry_lnorm(pars, g, entry, st, D, win))
  }, numeric(length(pars$perror)))
  return(list(ups = ups, lnorm = matrix(lnorm, ncol = 2)))
}

#' Combine the branches of an individual
#'
#' @param br Output of [.cd_branch_upward()].
#' @param prob Draws of the probability of the first branch.
#' @return A list with the log-likelihood for each draw and the posterior
#'   probability of each branch (a draw by branch matrix).
#' @keywords internal
.cd_branch_weights <- function(br, prob) {
  n_s <- nrow(br$lnorm)
  prob <- rep_len(prob, n_s)
  lw <- cbind(log(prob), log1p(-prob))
  num <- matrix(-Inf, n_s, 2)
  for (b in 1:2) {
    if (!is.null(br$ups[[b]])) {
      num[, b] <- br$ups[[b]]$loglik + br$ups[[b]]$lnorm
    }
  }
  lse <- function(m) {
    mx <- pmax(m[, 1], m[, 2])
    return(mx + log(exp(m[, 1] - mx) + exp(m[, 2] - mx)))
  }
  joint <- lw + num
  total <- lse(joint)
  return(list(
    loglik = total - lse(lw + br$lnorm),
    p_branch = exp(joint - total)
  ))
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

#' Sample one individual's pathway, true dates and error indicators
#'
#' For a known pathway this is [.cd_sample()]. For a latent outcome branch
#' each draw first samples the branch from its posterior probability, then
#' the dates given that branch.
#'
#' @inheritParams .cd_loglik
#' @return A list as from [.cd_sample()], with `NA` true dates for events
#'   outside a draw's branch, plus `events` (the events to report),
#'   `pathway` (the most likely pathway) and `p_pathway` (its probability).
#' @keywords internal
.cd_sample_row <- function(dates, g, branch, bg, tobs, tref, win, pars, st,
                           D, nerr, entry = 0L) {
  if (branch == 0L) {
    up <- .cd_upward(
      dates, g, tobs, tref, win, pars, st, D, nerr,
      entry = entry
    )
    smp <- .cd_sample(dates, g, pars, st, D, nerr, up)
    smp$events <- which(st$active[g, ] == 1L)
    smp$pathway <- g
    smp$p_pathway <- 1
    return(smp)
  }
  br <- .cd_branch_upward(
    dates, branch, bg, tobs, tref, win, pars, st, D, nerr, entry
  )
  p_branch <- .cd_branch_weights(br, pars$prob)$p_branch
  n_s <- nrow(p_branch)
  pick <- ifelse(stats::runif(n_s) < p_branch[, 1], 1L, 2L)
  true <- matrix(NA_integer_, n_s, length(dates))
  error <- matrix(NA, n_s, length(dates))
  for (b in 1:2) {
    if (is.null(br$ups[[b]]) || !any(pick == b)) next
    smp <- .cd_sample(dates, bg[b], pars, st, D, nerr, br$ups[[b]])
    true[pick == b, ] <- smp$true[pick == b, ]
    error[pick == b, ] <- smp$error[pick == b, ]
  }
  p <- colMeans(p_branch)
  best <- which.max(p)
  return(list(
    true = true, error = error,
    events = which(colSums(st$active[bg, , drop = FALSE]) > 0),
    pathway = bg[best], p_pathway = p[[best]]
  ))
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
