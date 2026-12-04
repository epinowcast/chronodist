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
#' log-likelihood of one individual uses [.cd_upward()], the R version of the
#' Stan likelihood.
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
#' list.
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
  up <- .cd_upward(
    rw$dates, rw$g, rw$tobs, rw$tref, rw$win, rw$pars,
    rw$info$structure, rw$info$max_delay, rw$info$n_err_days
  )
  return(rw$n * up$loglik)
}

#' @rdname chronodist-predict
.cd_posterior_predict <- function(i, prep, ...) {
  rw <- .cd_prep_row(i, prep)
  info <- rw$info
  if (!isTRUE(info$real_time)) {
    return(rep(sum(!is.na(rw$dates)), prep$ndraws))
  }
  rep_dates <- .cd_replicate(
    rw$dates, rw$g, rw$tobs, rw$tref, rw$win, rw$pars,
    info$structure, info$max_delay, info$n_err_days
  )
  return(as.integer(rowSums(!is.na(rep_dates))))
}

#' Replicate the recorded dates of one individual
#'
#' Draws the true root date from its posterior, simulates the later true
#' dates forward from the delays and records each event that has happened
#' by the observation time with probability `1 - pmiss`. A recorded date is
#' wrong with probability `perror`, in which case it is uniform over the
#' `nerr` days ending at `err_end`.
#'
#' @inheritParams .cd_upward
#' @param err_end Last day, relative to the anchor, an erroneous date can
#'   take. Defaults to `tobs`, which is only right when `tobs` is not
#'   capped (see [as_epidist_chronodist_model()]).
#' @return A draw by event matrix of replicated recorded dates relative to
#'   the anchor, `NA` where unrecorded.
#' @keywords internal
.cd_replicate <- function(dates, g, tobs, tref, win, pars, st, D, nerr,
                          err_end = tobs) {
  up <- .cd_upward(dates, g, tobs, tref, win, pars, st, D, nerr)
  n_s <- length(pars$perror)
  n_e <- length(dates)
  days <- up$grid
  r <- up$order[1]
  true <- matrix(NA_integer_, n_s, n_e)
  true[, r] <- vapply(seq_len(n_s), function(s) {
    w <- up$bel[[r]][s, ]
    w[!is.finite(w)] <- 0
    return(days[sample.int(length(w), 1, prob = w)])
  }, integer(1))
  for (e in up$order[-1]) {
    pmf <- pars$pmf[[st$pdelay[g, e]]]
    lags <- vapply(seq_len(n_s), function(s) {
      return(sample.int(D, 1, prob = pmf[s, ]) - 1L)
    }, integer(1))
    true[, e] <- true[, st$parent[g, e]] + lags
  }
  # The prepared observation time is capped where it no longer affects the
  # likelihood. Past the cap every event has happened.
  obs <- !is.na(dates)
  cap <- max(dates[obs]) + (st$depth[g] + 1L) * D
  tlim <- if (tobs >= cap) Inf else tobs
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
#'   parameters `pars` as used by [.cd_upward()] and the model `info`.
#' @keywords internal
.cd_prep_row <- function(i, prep) {
  info <- prep$family$chronodist
  if (is.null(info)) {
    cli::cli_abort("{.arg prep} is not from a {.pkg chronodist} model.")
  }
  n_e <- length(info$structure$events)
  vint <- vapply(
    seq_len(5 + n_e), function(j) prep$data[[paste0("vint", j)]][i],
    numeric(1)
  )
  dates <- vint[4 + seq_len(n_e)]
  dates[dates == .missing_date] <- NA
  return(list(
    dates = dates, g = vint[1], tobs = vint[2], tref = vint[3],
    win = vint[4], n = prep$data$vreal1[i],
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
#' @return A list with `pmf`, `perror`, `pmiss` and `pgrowth` as used by
#'   [.cd_upward()]. `pmiss` is a draw by event matrix with
#'   `pmiss_by_event = TRUE`.
#' @keywords internal
.cd_row_pars <- function(prep, i, info, cache = new.env()) {
  spec <- .cd_dpar_spec(structure(list(),
    delays = info$delays, structure = info$structure,
    real_time = info$real_time, primary = info$primary,
    pmiss_by_event = info$pmiss_by_event
  ))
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
    pgrowth = pg
  ))
}
