#' Pointwise log-likelihood and posterior predictions of a `chronodist` fit
#'
#' The `log_lik` and `posterior_predict` methods of the `chronodist` custom
#' family, used by [brms::log_lik()], [loo::loo()],
#' [brms::posterior_predict()] and [brms::pp_check()].
#'
#' Rows of the fitted data are unique patterns of recorded dates and
#' covariates, and `n` is the number of individuals sharing each pattern.
#' As in `epidist`, the log-likelihood of a row is that of one individual
#' times `n`, so the row log-likelihoods sum to the log-likelihood the model
#' is fitted to. `loo` then leaves out one pattern at a time, which is the
#' same as leaving out one individual only when every `n` is one. The
#' log-likelihood of one individual uses [.cd_loglik()], the R version of the
#' Stan likelihood, which sums over latent outcome branches.
#'
#' The response of the model is the number of dates recorded for an
#' individual, so `posterior_predict` replicates it for one individual of
#' each pattern. For each draw the true date of the root event is drawn from
#' its posterior given the recorded dates. The later true dates are then
#' simulated forward from the delays, as in [simulate_chronodist()]. In a
#' real-time fit an event is recorded if it has happened by the observation
#' time and is not missing, which has probability `1 - pmiss`. A
#' retrospective fit does not model missingness, so the recorded pattern is
#' kept and the replicated response equals the observed one. Replicates can
#' be zero, although an individual with no recorded date is not in a line
#' list. With latent outcome `branches`, each draw of an individual whose
#' branch is not known first samples the branch from its posterior
#' probability and then replicates the dates on that branch.
#'
#' @param i Row of the fitted data.
#' @param prep A `brmsprep` object.
#' @param ... Unused.
#' @return A vector with one value per draw.
#' @name chronodist-predict
#' @keywords internal
NULL

#' @rdname chronodist-predict
.cd_log_lik <- function(i, prep, ...) {
  rw <- .cd_prep_row(i, prep)
  ll <- .cd_loglik(
    rw$dates, rw$g, rw$branch, rw$bg, rw$tobs, rw$tref, rw$win, rw$pars,
    rw$info$structure, rw$info$max_delay, rw$info$n_err_days,
    entry = rw$entry
  )
  return(rw$n * ll)
}

#' @rdname chronodist-predict
.cd_posterior_predict <- function(i, prep, ...) {
  rw <- .cd_prep_row(i, prep)
  info <- rw$info
  if (!isTRUE(info$real_time)) {
    return(rep(sum(!is.na(rw$dates)), prep$ndraws))
  }
  rep_row <- function(g) {
    return(.cd_replicate(
      rw$dates, g, rw$tobs, rw$tref, rw$win, rw$pars,
      info$structure, info$max_delay, info$n_err_days,
      entry = rw$entry
    ))
  }
  if (rw$branch == 0L) {
    return(as.integer(rowSums(!is.na(rep_row(rw$g)))))
  }
  br <- .cd_branch_upward(
    rw$dates, rw$branch, rw$bg, rw$tobs, rw$tref, rw$win, rw$pars,
    info$structure, info$max_delay, info$n_err_days, rw$entry
  )
  p_first <- .cd_branch_weights(br, rw$pars$prob)$p_branch[, 1]
  pick <- ifelse(stats::runif(length(p_first)) < p_first, 1L, 2L)
  out <- integer(length(pick))
  for (b in unique(pick)) {
    n_rec <- rowSums(!is.na(rep_row(rw$bg[b])))
    out[pick == b] <- as.integer(n_rec[pick == b])
  }
  return(out)
}

#' Replicate the recorded dates of one individual
#'
#' Draws the true root date from its posterior, simulates the later true
#' dates forward from the delays and records each event that has happened
#' by the observation time with probability `1 - pmiss`. A recorded date is
#' wrong with probability `perror`, in which case it is uniform over the
#' `nerr` days ending at `err_end`. With an `entry` event, draws whose entry
#' event is after the observation time are redrawn, up to `max_tries`
#' times, so that every replicate is in the line list.
#'
#' @inheritParams .cd_upward
#' @param max_tries Maximum number of times a draw is redrawn so that its
#'   entry event is by the observation time. Draws still after it are kept.
#' @param err_end Last day, relative to the anchor, an erroneous date can
#'   take. Defaults to `tobs`, which is only right when `tobs` is not
#'   capped (see [as_epidist_chronodist_model()]).
#' @return A draw by event matrix of replicated recorded dates relative to
#'   the anchor, `NA` where unrecorded.
#' @keywords internal
.cd_replicate <- function(dates, g, tobs, tref, win, pars, st, D, nerr,
                          err_end = tobs, entry = 0L, max_tries = 100L) {
  up <- .cd_upward(dates, g, tobs, tref, win, pars, st, D, nerr, entry)
  n_s <- length(pars$perror)
  n_e <- length(dates)
  days <- up$grid
  r <- up$order[1]
  draw_true <- function(ss) {
    true <- matrix(NA_integer_, length(ss), n_e)
    true[, r] <- vapply(ss, function(s) {
      w <- up$bel[[r]][s, ]
      w[!is.finite(w)] <- 0
      return(days[sample.int(length(w), 1, prob = w)])
    }, integer(1))
    for (e in up$order[-1]) {
      pmf <- pars$pmf[[st$pdelay[g, e]]]
      lags <- vapply(ss, function(s) {
        return(sample.int(D, 1, prob = pmf[s, ]) - 1L)
      }, integer(1))
      true[, e] <- true[, st$parent[g, e]] + lags
    }
    return(true)
  }
  true <- draw_true(seq_len(n_s))
  # The prepared observation time is capped where it no longer affects the
  # likelihood. Past the cap every event has happened.
  obs <- !is.na(dates)
  cap <- max(dates[obs]) + (st$depth[g] + 1L) * D
  tlim <- if (tobs >= cap) Inf else tobs
  if (entry > 0L && is.finite(tlim)) {
    for (attempt in seq_len(max_tries)) {
      late <- which(true[, entry] > tlim)
      if (length(late) == 0) break
      true[late, ] <- draw_true(late)
    }
  }
  happened <- !is.na(true) & true <= tlim
  pmiss <- .cd_pmiss_matrix(pars$pmiss, n_s, n_e)
  if (is.null(pmiss)) pmiss <- 0
  recorded <- happened & matrix(stats::runif(n_s * n_e) >= pmiss, n_s, n_e)
  error <- recorded &
    matrix(stats::runif(n_s * n_e) < pars$perror, n_s, n_e)
  out <- ifelse(recorded, true, NA_integer_)
  n_err <- sum(error)
  if (n_err > 0) {
    out[error] <- err_end - sample.int(nerr, n_err, replace = TRUE) + 1L
  }
  return(out)
}

#' The inputs of one row of a `brmsprep` for the `chronodist` likelihood
#'
#' @inheritParams chronodist-predict
#' @return A list with the recorded `dates` (relative to the anchor, `NA`
#'   where unrecorded), `g`, `tobs`, `tref`, `win`, the count `n`, the
#'   `entry` event index (`0` for the root), the outcome `branch` code and
#'   branch pathways `bg` (see [.cd_loglik()]), the parameters `pars` as
#'   used by [.cd_upward()] and the model `info`.
#' @keywords internal
.cd_prep_row <- function(i, prep) {
  info <- prep$family$chronodist
  if (is.null(info)) {
    cli::cli_abort("{.arg prep} is not from a {.pkg chronodist} model.")
  }
  n_e <- length(info$structure$events)
  vint <- vapply(
    seq_len(6 + n_e), function(j) prep$data[[paste0("vint", j)]][i],
    numeric(1)
  )
  dates <- vint[4 + seq_len(n_e)]
  dates[dates == .missing_date] <- NA
  entry <- if (is.null(info$entry)) {
    0L
  } else {
    match(info$entry, info$structure$events)
  }
  bg <- if (is.null(info$branches)) {
    c(1L, 1L)
  } else {
    match(info$branches, info$structure$pathways)
  }
  return(list(
    dates = dates, g = vint[1], tobs = vint[2], tref = vint[3],
    win = vint[4], n = prep$data$vreal1[i], entry = entry,
    branch = vint[6 + n_e], bg = bg,
    pars = .cd_row_pars(prep, i, info, .cd_cache), info = info
  ))
}

# Delay pmfs are the same for every row of a stratum, so they are cached
# between calls. The cache lives in the namespace rather than the family, so
# it is not saved with a fit.
.cd_cache <- new.env(parent = emptyenv())

#' The `chronodist` parameters of one row
#'
#' @inheritParams chronodist-predict
#' @param info The model attributes, as stored in the family.
#' @param cache An environment of delay pmfs, keyed by their parameters.
#' @return A list with `pmf`, `perror`, `pmiss`, `pgrowth` and `prob` as
#'   used by [.cd_upward()] and [.cd_loglik()]. `pmiss` is a draw by event
#'   matrix with `pmiss_by_event = TRUE`.
#' @keywords internal
.cd_row_pars <- function(prep, i, info, cache = new.env()) {
  spec <- .cd_dpar_spec(do.call(structure, c(list(list()), info)))
  delays <- info$delays
  max_delay <- info$max_delay
  pg <- if ("pgrowth" %in% spec$dpars) {
    .cd_get_dpar(prep, "pgrowth", i)
  }
  # Keys can be longer than an environment allows a name to be, so they are
  # kept in a vector and matched.
  if (is.null(cache$keys) || length(cache$keys) > 100) {
    cache$keys <- character(0)
    cache$pmfs <- list()
  }
  pmf <- lapply(seq_len(nrow(delays)), function(k) {
    dp <- lapply(spec$delay[[k]], function(x) {
      return(.cd_get_dpar(prep, x, i))
    })
    key <- paste(delays$dist[k], max_delay, digest_vec(c(unlist(dp), pg)))
    at <- match(key, cache$keys)
    if (is.na(at)) {
      cache$keys <- c(cache$keys, key)
      cache$pmfs <- c(
        cache$pmfs, list(.cd_pmf(delays$dist[k], dp, max_delay, pg))
      )
      at <- length(cache$keys)
    }
    return(cache$pmfs[[at]])
  })
  perror <- .cd_get_dpar(prep, "perror", i)
  n_s <- length(perror)
  return(list(
    pmf = lapply(pmf, function(m) {
      return(m[rep_len(seq_len(nrow(m)), n_s), , drop = FALSE])
    }),
    perror = perror,
    pmiss = if (length(spec$pmiss) == 1) {
      .cd_get_dpar(prep, spec$pmiss, i)
    } else if (length(spec$pmiss) > 1) {
      matrix(
        vapply(spec$pmiss, function(dp) {
          return(.cd_get_dpar(prep, dp, i))
        }, numeric(n_s)),
        nrow = n_s
      )
    },
    pgrowth = pg,
    prob = if ("prob" %in% spec$dpars) .cd_get_dpar(prep, "prob", i)
  ))
}
