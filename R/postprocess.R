#' Posterior draws of each delay's mean and standard deviation
#'
#' Evaluates every delay's distributional parameters for the rows of
#' `newdata` and converts them to the mean and standard deviation of the
#' (untruncated) delay distribution.
#'
#' @param fit A fit from [epidist::epidist()] with an
#'   `epidist_chronodist_model`.
#' @param newdata Rows to evaluate the parameters at. Defaults to the first
#'   row of the fitted data, which is enough for an intercept-only model.
#' @param ndraws Number of posterior draws. `NULL` uses all of them.
#' @return A data frame with columns `.draw`, `.row`, `delay`, `from`, `to`,
#'   `pathway`, `family`, `mean` and `sd`.
#' @family postprocess
#' @export
chronodist_delay_draws <- function(fit, newdata = NULL, ndraws = NULL) {
  fit_data <- .cd_fit_data(fit)
  if (is.null(newdata)) newdata <- fit$data[1, , drop = FALSE]
  prep <- brms::prepare_predictions(fit, newdata = newdata, ndraws = ndraws)
  delays <- attr(fit_data, "delays")
  spec <- .cd_dpar_spec(fit_data)
  out <- list()
  for (i in seq_len(nrow(newdata))) {
    for (k in seq_len(nrow(delays))) {
      dp <- lapply(spec$delay[[k]], function(x) {
        return(.cd_get_dpar(prep, x, i))
      })
      fam <- .cd_r_family(delays$dist[k])
      out[[length(out) + 1]] <- data.frame(
        .draw = seq_along(dp[[1]]), .row = i,
        delay = paste(delays$from[k], "to", delays$to[k]),
        from = delays$from[k], to = delays$to[k],
        pathway = toString(delays$pathway[[k]]), family = delays$dist[k],
        mean = do.call(fam$mean, dp), sd = do.call(fam$sd, dp),
        stringsAsFactors = FALSE
      )
    }
  }
  return(do.call(rbind, out))
}

#' Summarise draws of delays or other quantities
#'
#' @param draws A data frame of draws, such as from
#'   [chronodist_delay_draws()].
#' @param vars Columns to summarise.
#' @param by Columns to group by.
#' @param probs Quantiles to report.
#' @return A data frame with the mean and quantiles of each variable.
#' @family postprocess
#' @export
summarise_draws_by <- function(draws, vars = c("mean", "sd"),
                               by = c(".row", "delay", "pathway"),
                               probs = c(0.025, 0.5, 0.975)) {
  by_cols <- intersect(by, names(draws))
  groups <- if (length(by_cols) == 0) {
    list(draws)
  } else {
    split(draws, draws[by_cols], drop = TRUE)
  }
  out <- lapply(groups, function(d) {
    rows <- lapply(vars, function(v) {
      qs <- stats::quantile(d[[v]], probs, names = FALSE)
      res <- data.frame(
        variable = v, estimate = mean(d[[v]]), stringsAsFactors = FALSE
      )
      res[paste0("q", probs * 100)] <- as.list(qs)
      return(res)
    })
    return(cbind(
      d[1, by_cols, drop = FALSE], do.call(rbind, rows),
      row.names = NULL
    ))
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  return(out)
}

#' Posterior draws of the error and missingness probabilities
#'
#' @inheritParams chronodist_delay_draws
#' @return A data frame with columns `.draw`, `.row`, `perror` and, for a
#'   real-time fit, `pmiss` or one `pmiss<event>` column per event.
#' @family postprocess
#' @export
chronodist_prob_draws <- function(fit, newdata = NULL, ndraws = NULL) {
  fit_data <- .cd_fit_data(fit)
  if (is.null(newdata)) newdata <- fit$data[1, , drop = FALSE]
  prep <- brms::prepare_predictions(fit, newdata = newdata, ndraws = ndraws)
  spec <- .cd_dpar_spec(fit_data)
  out <- lapply(seq_len(nrow(newdata)), function(i) {
    pe <- .cd_get_dpar(prep, "perror", i)
    res <- data.frame(.draw = seq_along(pe), .row = i, perror = pe)
    for (dp in spec$pmiss) res[[dp]] <- .cd_get_dpar(prep, dp, i)
    return(res)
  })
  return(do.call(rbind, out))
}

#' Reconstruct the true dates of each individual
#'
#' For each posterior draw, samples each individual's true event dates and
#' whether each recorded date is wrong, given the delays, error and
#' missingness probabilities of that draw. This gives the same outputs as
#' `chronofix`: the posterior probability that each recorded date is wrong
#' and a posterior for every true date, including those that are missing or
#' wrong. In a real-time fit it also gives the probability that an
#' unrecorded event has already happened.
#'
#' @inheritParams chronodist_delay_draws
#' @param data The `epidist_chronodist_model` the model was fitted to, with
#'   one row per individual.
#' @param ndraws Number of posterior draws to use.
#' @param thresholds Posterior error probabilities above which a recorded
#'   date is a possible, likely and highly likely error, as in `chronofix`.
#' @return A data frame with one row per individual and event in their
#'   group, giving the recorded date, the posterior probability it is wrong
#'   (`p_error`), the probability the event has happened by the observation
#'   time (`p_happened`, one without `obs_time`), the posterior mode and 95%
#'   interval of the true date, and a `status`. In a real-time fit the true
#'   date of an
#'   unrecorded event is summarised over the draws in which it has happened
#'   by the observation time, so an imputed date is never after it. It is
#'   `NA` if the event has not happened in any draw.
#' @family postprocess
#' @export
chronodist_dates <- function(fit, data, ndraws = 100,
                             thresholds = c(0.05, 0.5, 0.95)) {
  checkmate::assert_class(data, "epidist_chronodist_model")
  st <- attr(data, "structure")
  max_delay <- attr(data, "max_delay")
  nerr <- attr(data, "n_err_days")
  info <- attributes(data)[.cd_attrs()]
  prep <- brms::prepare_predictions(fit, newdata = data, ndraws = ndraws)
  date_cols <- paste0("cd_d", seq_along(st$events))
  cache <- new.env()
  out <- vector("list", nrow(data))
  for (i in seq_len(nrow(data))) {
    pars <- .cd_row_pars(prep, i, info, cache)
    dates <- unlist(data[i, date_cols], use.names = FALSE)
    dates[dates == .missing_date] <- NA
    g <- data$cd_pathway[i]
    up <- .cd_upward(
      dates, g, data$cd_tobs[i], data$cd_tref[i], data$cd_win[i], pars,
      st, max_delay, nerr,
      entry = .cd_entry_index(data)
    )
    smp <- .cd_sample(dates, g, pars, st, max_delay, nerr, up)
    anchor <- as.integer(data$.anchor[i])
    tobs_abs <- as.integer(data$.obs_time[i]) - anchor
    ev <- which(st$active[g, ] == 1L)
    true_ev <- smp$true[, ev, drop = FALSE]
    out[[i]] <- data.frame(
      .row = i,
      id = if (".id" %in% names(data)) data$.id[i] else i,
      pathway = st$pathways[g],
      event = st$events[ev],
      recorded = as.Date(anchor + dates[ev]),
      p_error = colMeans(smp$error[, ev, drop = FALSE]),
      p_happened = .cd_p_happened(true_ev, tobs_abs, isTRUE(info$real_time)),
      stringsAsFactors = FALSE
    )
    summ <- .cd_true_summary(
      true_ev, is.na(dates[ev]), tobs_abs, isTRUE(info$real_time)
    )
    out[[i]]$estimate <- as.Date(anchor + summ$estimate)
    out[[i]]$lower <- as.Date(anchor + summ$lower)
    out[[i]]$upper <- as.Date(anchor + summ$upper)
  }
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out$status <- .cd_status(out, thresholds, isTRUE(attr(data, "real_time")))
  return(out)
}

#' Probability that each event has happened by the observation time
#' @param true_ev A draw by event matrix of true dates.
#' @param tobs Observation time on the same scale.
#' @param real_time Whether the fit has an observation time.
#' @return One probability per event. Without an observation time every
#'   event is assumed to have happened, so each is one.
#' @keywords internal
.cd_p_happened <- function(true_ev, tobs, real_time) {
  if (!real_time) {
    return(rep(1, ncol(true_ev)))
  }
  return(colMeans(true_ev <= tobs))
}

#' Status of each date, following `chronofix_linelist()`
#' @param x Output rows of [chronodist_dates()].
#' @param thresholds Error probability thresholds.
#' @param real_time Whether unrecorded events may not have happened yet.
#' @return A character vector.
#' @keywords internal
.cd_status <- function(x, thresholds, real_time) {
  status <- rep("Correct", nrow(x))
  unrecorded <- is.na(x$recorded)
  status[unrecorded] <- "Imputed missing"
  if (real_time) {
    status[unrecorded & x$p_happened < 0.5] <- "Not yet happened"
  }
  pe <- x$p_error
  status[!unrecorded & pe >= thresholds[1]] <- "Possible error"
  status[!unrecorded & pe >= thresholds[2]] <- "Likely error"
  status[!unrecorded & pe >= thresholds[3]] <- "Highly likely error"
  return(status)
}

#' A corrected line list
#'
#' Turns [chronodist_dates()] output into a line list with one row per
#' individual, in the style of `chronofix_linelist()`. Recorded dates are kept
#' unless they are highly likely errors, in which case the most likely true
#' date replaces them. Missing dates are imputed with the most likely true
#' date when the event has probably happened.
#'
#' @param dates Output of [chronodist_dates()].
#' @return A data frame with one row per individual and, for each event, the
#'   corrected date and its status.
#' @family postprocess
#' @export
chronodist_linelist <- function(dates) {
  to_fix <- dates$status %in% c("Highly likely error", "Imputed missing")
  dates$corrected <- dates$recorded
  dates$corrected[to_fix] <- dates$estimate[to_fix]
  ids <- unique(dates[c(".row", "id", "pathway")])
  out <- ids
  for (e in unique(dates$event)) {
    d <- dates[dates$event == e, ]
    m <- match(ids$.row, d$.row)
    out[[e]] <- d$corrected[m]
    out[[paste0(e, "_status")]] <- d$status[m]
  }
  out$.row <- NULL
  return(out)
}

#' Posterior mode and 95% interval of each event's true date
#'
#' For an unrecorded event in a real-time fit the summary is over the draws
#' in which the event has happened by the observation time, as that is the
#' date a missing event would be imputed with.
#' @param true_ev Matrix of true date draws, draws by events.
#' @param unrecorded Logical, whether each event is unrecorded.
#' @param tobs Observation time on the same scale as `true_ev`.
#' @param real_time Logical, whether the fit is in real time.
#' @return A list of numeric vectors `estimate`, `lower` and `upper`.
#' @keywords internal
.cd_true_summary <- function(true_ev, unrecorded, tobs, real_time) {
  n_ev <- ncol(true_ev)
  out <- list(
    estimate = rep(NA_real_, n_ev), lower = rep(NA_real_, n_ev),
    upper = rep(NA_real_, n_ev)
  )
  for (e in seq_len(n_ev)) {
    x <- true_ev[, e]
    if (real_time && unrecorded[e]) {
      x <- x[x <= tobs]
    }
    if (length(x) == 0) {
      next
    }
    out$estimate[e] <- .mode(x)
    qs <- stats::quantile(x, c(0.025, 0.975), type = 1, names = FALSE)
    out$lower[e] <- qs[1]
    out$upper[e] <- qs[2]
  }
  return(out)
}

#' Most common value
#' @param x A vector.
#' @return The most frequent value of `x`, the first on ties.
#' @keywords internal
.mode <- function(x) {
  u <- unique(x)
  return(u[which.max(tabulate(match(x, u)))])
}

#' Key for a vector of numbers, used to cache delay pmfs
#' @param x A numeric vector.
#' @return A string.
#' @keywords internal
digest_vec <- function(x) {
  return(paste(signif(x, 10), collapse = ","))
}

#' Get a distributional parameter as a vector of draws
#' @param prep A `brmsprep` object.
#' @param dpar Parameter name.
#' @param i Row.
#' @return A numeric vector of draws.
#' @keywords internal
.cd_get_dpar <- function(prep, dpar, i) {
  x <- brms::get_dpar(prep, dpar, i = i)
  if (length(x) == 1) x <- rep(x, prep$ndraws)
  return(as.numeric(x))
}

#' The `epidist_chronodist_model` behind a fit
#' @param fit A fit.
#' @return The fitted data with its attributes.
#' @keywords internal
.cd_fit_data <- function(fit) {
  info <- fit$family$chronodist
  if (is.null(info)) {
    cli::cli_abort(
      "{.arg fit} was not fitted with an {.cls epidist_chronodist_model}."
    )
  }
  out <- fit$data
  for (a in names(info)) attr(out, a) <- info[[a]]
  return(out)
}
