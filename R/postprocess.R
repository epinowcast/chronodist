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
#'   `group`, `family`, `mean` and `sd`.
#' @family postprocess
#' @export
chronodist_delay_draws <- function(fit, newdata = NULL, ndraws = NULL) {
  data <- .cd_fit_data(fit)
  if (is.null(newdata)) newdata <- fit$data[1, , drop = FALSE]
  prep <- brms::prepare_predictions(fit, newdata = newdata, ndraws = ndraws)
  delays <- attr(data, "delays")
  spec <- .cd_dpar_spec(data)
  fams <- .delay_families()
  out <- list()
  for (i in seq_len(nrow(newdata))) {
    for (k in seq_len(nrow(delays))) {
      nm <- spec$delay[[k]]
      mu <- .cd_get_dpar(prep, nm[1], i)
      s <- .cd_get_dpar(prep, nm[2], i)
      fam <- fams[[delays$family[k]]]
      out[[length(out) + 1]] <- data.frame(
        .draw = seq_along(mu), .row = i,
        delay = paste(delays$from[k], "to", delays$to[k]),
        from = delays$from[k], to = delays$to[k],
        group = toString(delays$group[[k]]), family = delays$family[k],
        mean = fam$mean(mu, s), sd = fam$sd(mu, s)
      )
    }
  }
  do.call(rbind, out)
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
                               by = c(".row", "delay", "group"),
                               probs = c(0.025, 0.5, 0.975)) {
  by <- intersect(by, names(draws))
  groups <- split(draws, draws[by], drop = TRUE)
  out <- lapply(groups, function(d) {
    rows <- lapply(vars, function(v) {
      q <- stats::quantile(d[[v]], probs, names = FALSE)
      res <- data.frame(variable = v, estimate = mean(d[[v]]))
      res[paste0("q", probs * 100)] <- as.list(q)
      res
    })
    cbind(d[1, by, drop = FALSE], do.call(rbind, rows), row.names = NULL)
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

#' Posterior draws of the error and missingness probabilities
#'
#' @inheritParams chronodist_delay_draws
#' @return A data frame with columns `.draw`, `.row`, `perror` and, for a
#'   real-time fit, `pmiss`.
#' @family postprocess
#' @export
chronodist_prob_draws <- function(fit, newdata = NULL, ndraws = NULL) {
  data <- .cd_fit_data(fit)
  if (is.null(newdata)) newdata <- fit$data[1, , drop = FALSE]
  prep <- brms::prepare_predictions(fit, newdata = newdata, ndraws = ndraws)
  spec <- .cd_dpar_spec(data)
  out <- lapply(seq_len(nrow(newdata)), function(i) {
    pe <- .cd_get_dpar(prep, "perror", i)
    res <- data.frame(.draw = seq_along(pe), .row = i, perror = pe)
    if ("pmiss" %in% spec$dpars) res$pmiss <- .cd_get_dpar(prep, "pmiss", i)
    res
  })
  do.call(rbind, out)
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
#'   time (`p_happened`), the posterior mode and 95% interval of the true
#'   date, and a `status`.
#' @family postprocess
#' @export
chronodist_dates <- function(fit, data, ndraws = 100,
                             thresholds = c(0.05, 0.5, 0.95)) {
  checkmate::assert_class(data, "epidist_chronodist_model")
  st <- attr(data, "structure")
  D <- attr(data, "max_delay")
  nerr <- attr(data, "n_err_days")
  obs_time <- as.integer(attr(data, "obs_time"))
  delays <- attr(data, "delays")
  spec <- .cd_dpar_spec(data)
  growth <- "pgrowth" %in% spec$dpars
  prep <- brms::prepare_predictions(fit, newdata = data, ndraws = ndraws)
  date_cols <- paste0("cd_d", seq_along(st$events))
  cache <- new.env()
  out <- vector("list", nrow(data))
  for (i in seq_len(nrow(data))) {
    pg <- if (growth) .cd_get_dpar(prep, "pgrowth", i) else NULL
    pmf <- lapply(seq_len(nrow(delays)), function(k) {
      mu <- .cd_get_dpar(prep, spec$delay[[k]][1], i)
      s <- .cd_get_dpar(prep, spec$delay[[k]][2], i)
      key <- paste(k, digest_vec(c(mu, s, pg)))
      if (is.null(cache[[key]])) {
        cache[[key]] <- .cd_pmf(delays$family[k], mu, s, D, pg)
      }
      cache[[key]]
    })
    pars <- list(
      pmf = pmf, perror = .cd_get_dpar(prep, "perror", i),
      pmiss = if ("pmiss" %in% spec$dpars) {
        .cd_get_dpar(prep, "pmiss", i)
      },
      pgrowth = pg
    )
    n_s <- length(pars$perror)
    pars$pmf <- lapply(pars$pmf, function(m) m[rep_len(seq_len(nrow(m)), n_s), ,
                                                 drop = FALSE])
    dates <- unlist(data[i, date_cols], use.names = FALSE)
    dates[dates == .missing_date] <- NA
    g <- data$cd_group[i]
    up <- .cd_upward(
      dates, g, data$cd_tobs[i], data$cd_tref[i], data$cd_win[i], pars,
      st, D, nerr
    )
    smp <- .cd_sample(dates, g, pars, st, D, nerr, up)
    anchor <- as.integer(data$.anchor[i])
    tobs_abs <- obs_time - anchor
    ev <- which(st$active[g, ] == 1L)
    out[[i]] <- data.frame(
      .row = i,
      id = if (".id" %in% names(data)) data$.id[i] else i,
      group = st$groups[g],
      event = st$events[ev],
      recorded = as.Date(anchor + dates[ev]),
      p_error = colMeans(smp$error[, ev, drop = FALSE]),
      p_happened = colMeans(smp$true[, ev, drop = FALSE] <= tobs_abs),
      estimate = as.Date(anchor + apply(smp$true[, ev, drop = FALSE], 2, .mode)),
      lower = as.Date(anchor + apply(smp$true[, ev, drop = FALSE], 2,
        stats::quantile, 0.025, type = 1
      )),
      upper = as.Date(anchor + apply(smp$true[, ev, drop = FALSE], 2,
        stats::quantile, 0.975, type = 1
      ))
    )
  }
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out$status <- .cd_status(out, thresholds, isTRUE(attr(data, "real_time")))
  out
}

#' Status of each date, following `chronofix_linelist()`
#' @param x Output rows of [chronodist_dates()].
#' @param thresholds Error probability thresholds.
#' @param real_time Whether unrecorded events may not have happened yet.
#' @return A character vector.
#' @keywords internal
.cd_status <- function(x, thresholds, real_time) {
  status <- rep("Correct", nrow(x))
  missing <- is.na(x$recorded)
  status[missing] <- "Imputed missing"
  if (real_time) {
    status[missing & x$p_happened < 0.5] <- "Not yet happened"
  }
  pe <- x$p_error
  status[!missing & pe >= thresholds[1]] <- "Possible error"
  status[!missing & pe >= thresholds[2]] <- "Likely error"
  status[!missing & pe >= thresholds[3]] <- "Highly likely error"
  status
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
  replace <- dates$status %in% c("Highly likely error", "Imputed missing")
  dates$corrected <- dates$recorded
  dates$corrected[replace] <- dates$estimate[replace]
  ids <- unique(dates[c(".row", "id", "group")])
  out <- ids
  for (e in unique(dates$event)) {
    d <- dates[dates$event == e, ]
    m <- match(ids$.row, d$.row)
    out[[e]] <- d$corrected[m]
    out[[paste0(e, "_status")]] <- d$status[m]
  }
  out$.row <- NULL
  out
}

.mode <- function(x) {
  u <- unique(x)
  u[which.max(tabulate(match(x, u)))]
}

digest_vec <- function(x) {
  paste(signif(x, 10), collapse = ",")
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
  as.numeric(x)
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
  data <- fit$data
  for (a in names(info)) attr(data, a) <- info[[a]]
  data
}
