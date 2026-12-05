#' Posterior draws of each delay's parameters, mean and standard deviation
#'
#' Evaluates every delay's distributional parameters for the rows of
#' `newdata`. The mean, standard deviation and any quantiles of each
#' (untruncated) delay distribution are added with
#' [epidist::add_summaries()], as for other `epidist` models.
#'
#' The draws are in the long format of `tidybayes`, with one row per draw,
#' row of `newdata` and delay, so they work with `tidybayes` and `ggdist`
#' summaries such as `ggdist::median_qi()`.
#'
#' @param fit A fit from [epidist::epidist()] with an
#'   `epidist_chronodist_model`.
#' @param newdata Rows to evaluate the parameters at. Defaults to the first
#'   row of the fitted data, which is enough for an intercept-only model.
#' @param ndraws Number of posterior draws. `NULL` uses all of them.
#' @param probs Optional quantiles of each delay to add, passed to
#'   [epidist::add_summaries()]. A column `q50` holds the median, for
#'   example.
#' @return A data frame with columns `.row` (the row of `newdata`),
#'   `.chain`, `.iteration`, `.draw`, `delay`, `from`, `to`, `pathway`,
#'   `family`, the delay's distributional parameters in the family's own
#'   names (for example `mu` and `sigma`), `mean`, `sd` and any quantiles.
#'   Parameters a delay's family does not have are `NA`.
#' @family postprocess
#' @examples
#' \dontrun{
#' # Fitting compiles a Stan model, so this is not run on CRAN.
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' draws <- chronodist_delay_draws(fit, ndraws = 100)
#' head(draws)
#' }
#' @export
chronodist_delay_draws <- function(fit, newdata = NULL, ndraws = NULL,
                                   probs = NULL) {
  fit_data <- .cd_fit_data(fit)
  if (is.null(newdata)) newdata <- fit$data[1, , drop = FALSE]
  pp <- .cd_prepare(fit, newdata, ndraws)
  return(.cd_delay_draws(
    pp$prep, fit_data, pp$index, seq_len(nrow(newdata)), probs
  ))
}

#' Long draws of each delay from a `brmsprep`
#' @param prep A `brmsprep` object.
#' @param data The `epidist_chronodist_model` behind it.
#' @param index Output of [.cd_draw_index()] for the draws in `prep`.
#' @param rows Rows of `prep` to use.
#' @param probs Optional quantiles, as in [chronodist_delay_draws()].
#' @return A data frame as returned by [chronodist_delay_draws()].
#' @keywords internal
.cd_delay_draws <- function(prep, data, index, rows, probs = NULL) {
  delays <- attr(data, "delays")
  spec <- .cd_dpar_spec(data)
  out <- lapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    by_row <- lapply(rows, function(i) {
      d <- data.frame(
        .row = i, index,
        delay = paste(delays$from[k], "to", delays$to[k]),
        from = delays$from[k], to = delays$to[k],
        pathway = toString(delays$pathway[[k]]), family = delays$dist[k],
        stringsAsFactors = FALSE
      )
      for (j in seq_along(fam$dpars)) {
        d[[fam$dpars[j]]] <- .cd_get_dpar(prep, spec$delay[[k]][j], i)
      }
      return(d)
    })
    return(.cd_add_summaries(do.call(rbind, by_row), fam, probs))
  })
  return(.cd_rbind_fill(out))
}

#' Add delay summaries with `epidist`
#'
#' Uses [epidist::add_summaries()]. It has no closed form for the
#' exponential, so an exponential delay is summarised as a gamma with shape
#' one, which is the same distribution.
#' @param draws Draws of one delay with its parameters as columns.
#' @param family The delay's family.
#' @param probs Optional quantiles.
#' @return `draws` with `mean`, `sd` and any quantile columns, as a data
#'   frame.
#' @keywords internal
.cd_add_summaries <- function(draws, family, probs = NULL) {
  if (identical(.cd_family_name(family), "exponential")) {
    draws$shape <- 1
    out <- epidist::add_summaries(
      draws,
      family = brms::brmsfamily("gamma", link = "log"), probs = probs
    )
    out$shape <- NULL
  } else {
    out <- epidist::add_summaries(draws, family = family, probs = probs)
  }
  out <- as.data.frame(out)
  attr(out, "epidist_family") <- NULL
  attr(out, "epidist_vars") <- NULL
  return(out)
}

#' Bind data frames, filling missing columns with `NA`
#' @param x A list of data frames.
#' @return A data frame.
#' @keywords internal
.cd_rbind_fill <- function(x) {
  cols <- unique(unlist(lapply(x, names)))
  x <- lapply(x, function(d) {
    d[setdiff(cols, names(d))] <- NA_real_
    return(d[cols])
  })
  out <- do.call(rbind, x)
  rownames(out) <- NULL
  return(out)
}

#' Prepare predictions for a set of posterior draws
#'
#' Picks the draws, so their chain and iteration are known, and passes them
#' to [brms::prepare_predictions()]. With a root curve, rows for the days of
#' its window are added after those of `newdata`.
#' @param fit A `brmsfit`.
#' @param newdata Data to predict for.
#' @param ndraws Number of draws, or `NULL` for all of them.
#' @return A list with `prep`, a `brmsprep`, and `index`, from
#'   [.cd_draw_index()].
#' @keywords internal
.cd_prepare <- function(fit, newdata, ndraws = NULL) {
  total <- brms::ndraws(fit)
  draw_ids <- if (is.null(ndraws) || ndraws >= total) {
    seq_len(total)
  } else {
    sort(sample.int(total, ndraws))
  }
  info <- fit$family$chronodist
  if (identical(info$primary, "curve") && is.null(info$root_lq) &&
    !any(newdata$n == 0)) {
    # The root curve is read from rows holding the days of its window,
    # placed after the rows asked for.
    newdata <- rbind(
      as.data.frame(newdata), .cd_window_rows(as.data.frame(newdata), info$cd_W)
    )
  }
  prep <- brms::prepare_predictions(
    fit,
    newdata = newdata, draw_ids = draw_ids
  )
  index <- .cd_draw_index(
    draw_ids, brms::nchains(fit), brms::niterations(fit)
  )
  return(list(prep = prep, index = index))
}

#' Chain, iteration and draw of a set of posterior draws
#'
#' Follows `tidybayes`, where draws are numbered across chains.
#' @param draw_ids Draw numbers.
#' @param nchains Number of chains.
#' @param niterations Number of post-warmup iterations per chain.
#' @return A data frame with columns `.chain`, `.iteration` and `.draw`.
#'   Chain and iteration are `NA` when the draws do not fit the chains.
#' @keywords internal
.cd_draw_index <- function(draw_ids, nchains, niterations) {
  draw_ids <- as.integer(draw_ids)
  known <- !is.na(niterations) && !is.na(nchains) &&
    max(draw_ids) <= nchains * niterations
  if (!known) {
    cli::cli_warn(c(
      "The draws do not match the chains of the fit.",
      i = "{.field .chain} and {.field .iteration} are {.val NA}."
    ))
    na <- rep(NA_integer_, length(draw_ids))
    return(data.frame(.chain = na, .iteration = na, .draw = draw_ids))
  }
  niterations <- as.integer(niterations)
  return(data.frame(
    .chain = (draw_ids - 1L) %/% niterations + 1L,
    .iteration = (draw_ids - 1L) %% niterations + 1L,
    .draw = draw_ids
  ))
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
#' @examples
#' draws <- data.frame(
#'   delay = rep(c("onset_report", "onset_hosp"), each = 100),
#'   mean = c(rnorm(100, 3, 0.2), rnorm(100, 5, 0.3)),
#'   sd = c(rnorm(100, 2, 0.1), rnorm(100, 3, 0.2))
#' )
#' summarise_draws_by(draws, by = "delay")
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
#' The draws are in the long format of `tidybayes`, with one row per draw
#' and row of `newdata` and one column per probability.
#'
#' @inheritParams chronodist_delay_draws
#' @return A data frame with columns `.row`, `.chain`, `.iteration`,
#'   `.draw`, `perror` and, for a real-time fit, `pmiss` or one
#'   `pmiss<event>` column per event.
#' @family postprocess
#' @examples
#' \dontrun{
#' # Fitting compiles a Stan model, so this is not run on CRAN.
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(chronodist_prob_draws(fit))
#' }
#' @export
chronodist_prob_draws <- function(fit, newdata = NULL, ndraws = NULL) {
  fit_data <- .cd_fit_data(fit)
  if (is.null(newdata)) newdata <- fit$data[1, , drop = FALSE]
  pp <- .cd_prepare(fit, newdata, ndraws)
  return(.cd_prob_draws(pp$prep, fit_data, pp$index, seq_len(nrow(newdata))))
}

#' Long draws of the error and missingness probabilities from a `brmsprep`
#' @inheritParams .cd_delay_draws
#' @return A data frame as returned by [chronodist_prob_draws()].
#' @keywords internal
.cd_prob_draws <- function(prep, data, index, rows) {
  spec <- .cd_dpar_spec(data)
  out <- lapply(rows, function(i) {
    res <- data.frame(.row = i, index)
    for (dp in c("perror", spec$pmiss)) res[[dp]] <- .cd_get_dpar(prep, dp, i)
    return(res)
  })
  return(do.call(rbind, out))
}

#' Posterior draws of the true dates of each individual
#'
#' For each posterior draw, samples each individual's true event dates and
#' whether each recorded date is wrong, given the delays, error and
#' missingness probabilities of that draw. The draws are in the long format
#' of `tidybayes`. [chronodist_dates()] summarises the same samples.
#'
#' @inheritParams chronodist_delay_draws
#' @param data The `epidist_chronodist_model` the model was fitted to, with
#'   one row per individual. `fit$data` is aggregated to unique patterns, so
#'   pass the data from [as_epidist_chronodist_model()] instead.
#' @param ndraws Number of posterior draws to use.
#' @return A data frame with one row per individual, event in their group
#'   and draw. Columns are `.row`, `id`, `pathway`, `event`, `.chain`,
#'   `.iteration`, `.draw`, the `recorded` date, the sampled true `date`
#'   and `error`, whether the recorded date is wrong in that draw (`NA` if
#'   it is unrecorded). In a real-time fit a true date after the observation
#'   time means the event has not happened yet.
#' @family postprocess
#' @examples
#' \dontrun{
#' # Fitting compiles a Stan model, so this is not run on CRAN.
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(chronodist_date_draws(fit, data, ndraws = 20))
#' }
#' @export
chronodist_date_draws <- function(fit, data, ndraws = 100) {
  checkmate::assert_class(data, "epidist_chronodist_model")
  data <- .cd_drop_window_rows(data)
  pp <- .cd_prepare(fit, data, ndraws)
  return(.cd_date_rows(pp$prep, data, function(s) {
    return(.cd_row_draws(s, pp$index))
  }))
}

#' Sample the true dates of every row and apply a function to each
#'
#' [chronodist_dates()] summarises each row as it goes rather than building
#' the long draws of [chronodist_date_draws()], which keeps it fast and small
#' for large line lists.
#' @param prep A `brmsprep` object for the rows of `data`.
#' @param data An `epidist_chronodist_model`.
#' @param fun A function of one row's samples, a list with `row`, `id`,
#'   `pathway`, `events`, `recorded` (dates), `tobs` (the row's observation
#'   time as days since 1970-01-01), `true` (a draws by events
#'   matrix of true dates as days since 1970-01-01) and `error` (a draws by
#'   events logical matrix, `NA` for unrecorded events). It returns a data
#'   frame.
#' @return The row-bound output of `fun`.
#' @keywords internal
.cd_date_rows <- function(prep, data, fun) {
  st <- attr(data, "structure")
  max_delay <- attr(data, "max_delay")
  nerr <- attr(data, "n_err_days")
  info <- attributes(data)[.cd_attrs()]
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
    ev <- which(st$active[g, ] == 1L)
    out[[i]] <- fun(list(
      row = i,
      id = if (".id" %in% names(data)) data$.id[i] else i,
      pathway = st$pathways[g],
      events = st$events[ev],
      recorded = as.Date(anchor + dates[ev]),
      tobs = as.numeric(data$.obs_time[i]),
      true = anchor + smp$true[, ev, drop = FALSE],
      error = smp$error[, ev, drop = FALSE]
    ))
  }
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  return(out)
}

#' Long draws of one row's true dates
#' @param s One row's samples, as passed to `fun` by [.cd_date_rows()].
#' @param index Output of [.cd_draw_index()] for the draws.
#' @return A data frame as returned by [chronodist_date_draws()].
#' @keywords internal
.cd_row_draws <- function(s, index) {
  n_s <- nrow(s$true)
  n_ev <- length(s$events)
  return(data.frame(
    .row = s$row, id = s$id, pathway = s$pathway,
    event = rep(s$events, each = n_s),
    index[rep(seq_len(n_s), n_ev), , drop = FALSE],
    recorded = rep(s$recorded, each = n_s),
    date = as.Date(as.vector(s$true)),
    error = as.vector(s$error),
    stringsAsFactors = FALSE
  ))
}

#' Summarise the true dates of each individual
#'
#' Summarises the same samples as [chronodist_date_draws()]. This gives the
#' same outputs as `chronofix`: the posterior probability that each recorded
#' date is wrong and a posterior for every true date, including those that
#' are missing or wrong. In a real-time fit it also gives the probability
#' that an unrecorded event has already happened.
#'
#' @inheritParams chronodist_date_draws
#' @param thresholds Posterior error probabilities above which a recorded
#'   date is a possible, likely and highly likely error, as in `chronofix`.
#' @param estimate How to summarise each true date. `"median"`, the default,
#'   is the posterior median. `"mode"` is the most common day, as in
#'   `chronofix`. The delay back from a later event to a missing onset is
#'   right skewed, so the mode places missing onsets too late.
#' @return A data frame with one row per individual and event in their
#'   group, giving the recorded date, the posterior probability it is wrong
#'   (`p_error`), the probability the event has happened by the observation
#'   time (`p_happened`, one without `obs_time`), the `estimate` and 95%
#'   interval of the true date, and a `status`. In a real-time fit the true
#'   date of an unrecorded event is summarised over the draws in which it has
#'   happened by the observation time, so an imputed date is never after it.
#'   It is `NA` if the event has not happened in any draw.
#' @family postprocess
#' @examples
#' \dontrun{
#' # Fitting compiles a Stan model, so this is not run on CRAN.
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(chronodist_dates(fit, data))
#' }
#' @export
chronodist_dates <- function(fit, data, ndraws = 100,
                             thresholds = c(0.05, 0.5, 0.95),
                             estimate = c("median", "mode")) {
  checkmate::assert_class(data, "epidist_chronodist_model")
  estimate <- match.arg(estimate)
  data <- .cd_drop_window_rows(data)
  pp <- .cd_prepare(fit, data, ndraws)
  real_time <- isTRUE(attr(data, "real_time"))
  out <- .cd_date_rows(pp$prep, data, function(s) {
    return(.cd_row_summary(s, real_time, estimate))
  })
  out$status <- .cd_status(out, thresholds, real_time)
  return(out)
}

#' Summarise one row's true dates
#' @inheritParams .cd_row_draws
#' @param real_time Logical, whether the fit is in real time.
#' @param estimate `"median"` or `"mode"`, as in [chronodist_dates()].
#' @return A data frame as returned by [chronodist_dates()], without
#'   `status`.
#' @keywords internal
.cd_row_summary <- function(s, real_time, estimate = "median") {
  summ <- .cd_true_summary(
    s$true, is.na(s$recorded), s$tobs, real_time, estimate
  )
  return(data.frame(
    .row = s$row, id = s$id, pathway = s$pathway, event = s$events,
    recorded = s$recorded, p_error = colMeans(s$error),
    p_happened = .cd_p_happened(s$true, s$tobs, real_time),
    estimate = as.Date(summ$estimate), lower = as.Date(summ$lower),
    upper = as.Date(summ$upper), stringsAsFactors = FALSE
  ))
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

#' Imputed line lists
#'
#' There is no single corrected line list, only a posterior over the true
#' dates. Each imputed line list is one joint posterior draw of every
#' person's true dates, so the delays within a person are consistent.
#' Run the analysis on each
#' imputation and pool the results, for example with Rubin's rules as in
#' `mice::pool()`.
#'
#' In a real-time fit an unrecorded event that has not happened by the
#' observation time in a draw stays `NA` in that imputation.
#'
#' `summary = "best"` instead returns a single best guess in the style of
#' `chronofix_linelist()`. Recorded dates are kept unless they are highly
#' likely errors, in which case the estimated true date replaces them.
#' Missing dates are imputed with the estimated true date when the event
#' has probably happened. This understates the uncertainty, so it warns.
#'
#' @inheritParams chronodist_date_draws
#' @param m Number of imputations, each from a different posterior draw.
#'   If the fit has fewer draws, it warns and uses all of them.
#' @param summary `"none"`, the default, for `m` imputed line lists, or
#'   `"best"` for a single best guess.
#' @param ... With `summary = "best"`, passed to [chronodist_dates()], for
#'   example `ndraws` or `estimate`.
#' @return By default a data frame in long format with one row per
#'   imputation and person. Columns are `.imputation`, `.chain`,
#'   `.iteration`, `.draw`, `id`, `pathway` and one date column per event.
#'   With `summary = "best"` a data frame with one row per person and, for
#'   each event, the corrected date and its status.
#' @family postprocess
#' @examples
#' \dontrun{
#' # Fitting compiles a Stan model, so this is not run on CRAN.
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(chronodist_linelist(fit, data, m = 5))
#' chronodist_linelist(fit, data, summary = "best")
#' }
#' @export
chronodist_linelist <- function(fit, data, m = 10,
                                summary = c("none", "best"), ...) {
  checkmate::assert_class(data, "epidist_chronodist_model")
  data <- .cd_drop_window_rows(data)
  summary <- match.arg(summary)
  if (summary == "best") {
    cli::cli_warn(c(
      "A single best-guess line list understates the uncertainty in the
       corrected and imputed dates.",
      i = "Use the default imputations and pool results over them."
    ))
    return(.cd_best_linelist(chronodist_dates(fit, data, ...)))
  }
  checkmate::assert_count(m, positive = TRUE)
  pp <- .cd_prepare(fit, data, m)
  if (nrow(pp$index) < m) {
    cli::cli_warn(c(
      "{.arg m} is {m} but the fit has only {nrow(pp$index)} posterior draws.",
      i = "Returning {nrow(pp$index)} imputations."
    ))
  }
  return(.cd_imputations(pp$prep, data, pp$index))
}

#' Imputed line lists from a `brmsprep`
#' @inheritParams .cd_delay_draws
#' @return A data frame as returned by [chronodist_linelist()].
#' @keywords internal
.cd_imputations <- function(prep, data, index) {
  real_time <- isTRUE(attr(data, "real_time"))
  long <- .cd_date_rows(prep, data, function(s) {
    true <- s$true
    if (real_time) {
      later <- sweep(true > s$tobs, 2, is.na(s$recorded), "&")
      true[later] <- NA
    }
    n_s <- nrow(true)
    return(data.frame(
      .imputation = rep(seq_len(n_s), length(s$events)),
      .row = s$row, id = s$id, pathway = s$pathway,
      event = rep(s$events, each = n_s),
      date = as.Date(as.vector(true)), stringsAsFactors = FALSE
    ))
  })
  out <- unique(long[c(".imputation", ".row", "id", "pathway")])
  out <- out[order(out$.imputation, out$.row), ]
  key <- paste(out$.imputation, out$.row)
  for (e in unique(long$event)) {
    d <- long[long$event == e, ]
    out[[e]] <- d$date[match(key, paste(d$.imputation, d$.row))]
  }
  out <- cbind(
    .imputation = out$.imputation, index[out$.imputation, , drop = FALSE],
    out[setdiff(names(out), c(".imputation", ".row"))]
  )
  rownames(out) <- NULL
  return(out)
}

#' A single best-guess line list
#' @param dates Output of [chronodist_dates()].
#' @return A data frame as returned by `chronodist_linelist(summary =
#'   "best")`.
#' @keywords internal
.cd_best_linelist <- function(dates) {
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

#' Estimate and 95% interval of each event's true date
#'
#' For an unrecorded event in a real-time fit the summary is over the draws
#' in which the event has happened by the observation time, as that is the
#' date a missing event would be imputed with.
#' @param true_ev Matrix of true date draws, draws by events.
#' @param unrecorded Logical, whether each event is unrecorded.
#' @param tobs Observation time on the same scale as `true_ev`.
#' @param real_time Logical, whether the fit is in real time.
#' @param estimate `"median"` or `"mode"`, as in [chronodist_dates()].
#' @return A list of numeric vectors `estimate`, `lower` and `upper`.
#' @keywords internal
.cd_true_summary <- function(true_ev, unrecorded, tobs, real_time,
                             estimate = "median") {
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
    qs <- stats::quantile(x, c(0.025, 0.5, 0.975), type = 1, names = FALSE)
    out$estimate[e] <- if (estimate == "mode") .mode(x) else qs[2]
    out$lower[e] <- qs[1]
    out$upper[e] <- qs[3]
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

#' Posterior draws of the root curve
#'
#' The prior on the date of the root event fitted with
#' `primary = "curve"` in [as_epidist_chronodist_model()]. It is the share
#' of root events, usually onsets, on each day of the root window, among
#' individuals who would be in the line list without truncation. The draws
#' are in the long format of `tidybayes`.
#'
#' @inheritParams chronodist_delay_draws
#' @return A data frame with columns `.chain`, `.iteration`, `.draw`,
#'   `date` and `prior`, the probability of the root falling on that date.
#'   Each draw's `prior` sums to one over the root window.
#' @family postprocess
#' @export
chronodist_root_draws <- function(fit, ndraws = NULL) {
  info <- .cd_fit_data(fit)
  if (!identical(attr(info, "primary"), "curve")) {
    cli::cli_abort(
      "{.arg fit} has no root curve. Fit it with {.code primary = \"curve\"}."
    )
  }
  pp <- .cd_prepare(fit, fit$data[1, , drop = FALSE], ndraws)
  attrs <- attributes(info)
  lq <- .cd_row_pars(
    pp$prep, 1L, attrs[intersect(.cd_attrs(), names(attrs))]
  )$lroot
  W <- ncol(lq)
  n_s <- nrow(lq)
  return(data.frame(
    pp$index[rep(seq_len(n_s), W), , drop = FALSE],
    date = rep(attr(info, "date_min") + seq_len(W) - 1L, each = n_s),
    prior = as.vector(exp(lq)),
    row.names = NULL
  ))
}

#' Drop the rows that hold the days of the root window
#'
#' A fit with a smooth root curve has one row per day of the root window,
#' with no individuals (see [.cd_window_rows()]). They are dropped when such
#' data, for example `fit$data`, are passed to the date functions.
#' @param data An `epidist_chronodist_model`.
#' @return `data` without rows whose weight `n` is zero.
#' @keywords internal
.cd_drop_window_rows <- function(data) {
  keep <- data$n != 0
  if (all(keep)) {
    return(data)
  }
  attrs <- attributes(data)
  out <- data[keep, , drop = FALSE]
  rownames(out) <- NULL
  for (a in setdiff(names(attrs), c("names", "row.names"))) {
    attr(out, a) <- attrs[[a]]
  }
  return(out)
}
