#' Posterior predictive draws of the recorded dates
#'
#' Replicates the recorded dates of every individual in the line list, for
#' each posterior draw, as the date-level counterpart of
#' `tidybayes::add_predicted_draws()`. Comparing these replicates with the
#' recorded dates is a posterior predictive check of the whole observation
#' model: the delays, missingness, errors, right censoring and right
#' truncation.
#'
#' For each draw, the true date of the root event is drawn from its
#' posterior given the individual's recorded dates, and the later true dates
#' are simulated forward from the delays. An event is recorded if it has
#' happened by the observation time and is not missing, which has
#' probability `1 - pmiss`. When no row is censored and the model fixes
#' `pmiss` (see [as_epidist_chronodist_model()]), each replicate instead
#' records the events the individual has recorded. A recorded date is
#' wrong with probability
#' `perror`, in which case it is uniform over the root window, from
#' `date_min` to the observation time. As the likelihood is conditioned on
#' at least one recorded date, so are the replicates. The model is fitted
#' to unique patterns of recorded dates, so each row is expanded to one
#' individual per count in `n`.
#'
#' @inheritParams chronodist_prob_draws
#' @param newdata Rows to replicate, either the fitted data or an
#'   `epidist_chronodist_model` from [as_epidist_chronodist_model()].
#'   Defaults to the fitted data, so every individual in the line list.
#' @return A `tibble` in the long format of `tidybayes`, with one row per
#'   individual, event in their pathway and draw. Columns are the strata
#'   columns of `newdata` (the variables in the model's formulas), `.row`
#'   (the row of `newdata`), `.chain`, `.iteration`, `.draw`, `id` (the
#'   `id` column given to [as_epidist_chronodist_model()], or an individual
#'   numbered across rows after expanding each by `n`; a row with an `id`
#'   and a count above one gives each of its individuals that `id`),
#'   `pathway`, `event`,
#'   the `recorded` date, the replicated recorded
#'   date `.prediction` (`NA` where unrecorded) and `error`, whether the
#'   replicated date is wrong (`NA` where unrecorded).
#' @family postprocess
#' @examples
#' \dontrun{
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
#' head(chronodist_predicted_draws(fit, ndraws = 20))
#' }
#' @export
chronodist_predicted_draws <- function(object, newdata = NULL,
                                       ndraws = NULL, ...) {
  fit_data <- .cd_fit_data(object)
  if (is.null(newdata)) {
    newdata <- fit_data
  }
  assert_data_frame(newdata, min.rows = 1)
  assert_names(
    names(newdata),
    must.include = c(.cd_vint_cols(attr(fit_data, "structure")), "n")
  )
  # The fit's attributes describe the model, so they fill in any that
  # `newdata` lacks.
  newdata <- .cd_set_attrs(newdata, .cd_info(object), overwrite = FALSE)
  newdata <- .cd_pathway_data(object, .cd_drop_window_rows(newdata))
  pp <- .cd_prepare(object, newdata, ndraws, ...)
  return(tibble::as_tibble(.cd_predicted_draws(
    pp$prep, newdata, pp$index,
    strata = .cd_strata_cols(object, newdata)
  )))
}

#' Long posterior predictive draws of the recorded dates from a `brmsprep`
#' @inheritParams .cd_delay_draws
#' @param data The rows of `prep`, with a count `n` for each.
#' @return A data frame as returned by [chronodist_predicted_draws()].
#' @keywords internal
.cd_predicted_draws <- function(prep, data, index, strata = NULL) {
  anchor <- as.numeric(.cd_row_anchor(data))
  counts <- .cd_row_counts(data)
  first_id <- cumsum(c(0L, counts))
  n_s <- nrow(index)
  cache <- new.env()
  unit <- data[["cd_unit"]]
  out <- lapply(which(counts > 0), function(i) {
    rw <- .cd_prep_row(i, prep, cache)
    st <- rw$info$structure
    lpp <- .cd_row_lpp(prep, i)
    set <- if (is.null(lpp)) rw$g else .cd_paths_set(data, i)
    # Each pathway's parameters, from the individual's row for it.
    pars <- lapply(set, function(k) {
      at <- i
      if (!is.null(unit)) {
        at <- which(unit == unit[i] & data$cd_pathway == k)[1]
      }
      if (is.na(at) || at == i) {
        return(rw$pars)
      }
      return(.cd_row_pars(prep, at, cache))
    })
    reps <- Map(function(k, p) {
      return(.cd_replicate(
        rw$dates, k, rw$tobs, rw$tref, rw$win, p, st, rw$info$max_delay,
        entry = rw$entry, copies = counts[i], ewin = rw$ewin
      ))
    }, set, pars)
    rep_dates <- reps[[1]]
    err <- attr(rep_dates, "error")
    # Each replicate takes the pathway it samples from its posterior.
    pick <- rep(1L, nrow(rep_dates))
    if (length(set) > 1L) {
      ups <- Map(function(k, p) {
        return(.cd_upward(
          rw$dates, k, rw$tobs, rw$tref, rw$win, p, st, rw$info$max_delay,
          entry = rw$entry, ewin = rw$ewin
        ))
      }, set, pars)
      pick <- unlist(lapply(seq_len(counts[i]), function(cp) {
        return(.cd_pick_pathway(set, ups, lpp))
      }))
      for (j in seq_along(set)[-1]) {
        at <- pick == j
        rep_dates[at, ] <- reps[[j]][at, ]
        err[at, ] <- attr(reps[[j]], "error")[at, ]
      }
    }
    ev <- which(colSums(st$active[set, , drop = FALSE]) > 0)
    n_rep <- nrow(rep_dates)
    ids <- if (".id" %in% names(data)) {
      rep(data$.id[i], counts[i])
    } else {
      first_id[i] + seq_len(counts[i])
    }
    d <- data.frame(
      .row = if (is.null(unit)) i else unit[i],
      index[rep(seq_len(n_s), counts[i] * length(ev)), , drop = FALSE],
      id = rep(rep(ids, each = n_s), length(ev)),
      pathway = rep(st$pathways[set[pick]], length(ev)),
      event = rep(st$events[ev], each = n_rep),
      recorded = rep(as.Date(anchor[i] + rw$dates[ev]), each = n_rep),
      .prediction = as.Date(anchor[i] + as.vector(rep_dates[, ev])),
      error = as.vector(err[, ev]),
      stringsAsFactors = FALSE
    )
    d$.data_row <- i
    return(d)
  })
  out <- do.call(rbind, out)
  if (!is.null(strata)) {
    out <- cbind(strata[out$.data_row, , drop = FALSE], out)
  }
  out$.data_row <- NULL
  rownames(out) <- NULL
  return(out)
}

#' The number of individuals in each row
#'
#' The fitted data are aggregated to unique patterns, with the number of
#' individuals of each in `n`.
#' @param data An `epidist_chronodist_model`, or the data of a fit.
#' @return An integer vector.
#' @keywords internal
.cd_row_counts <- function(data) {
  return(as.integer(round(data$n)))
}

#' The anchor date of each row
#'
#' Recorded dates are stored relative to the row's anchor, its earliest
#' recorded date. The fitted data are aggregated without the anchor, so it
#' is recovered from the first day of the row's root window, which is
#' `date_min`.
#' @param data An `epidist_chronodist_model`, or the data of a fit with its
#'   attributes.
#' @return A `Date` vector.
#' @keywords internal
.cd_row_anchor <- function(data) {
  if (".anchor" %in% names(data)) {
    return(data$.anchor)
  }
  return(as.Date(as.numeric(attr(data, "date_min")) - data$cd_tref))
}
