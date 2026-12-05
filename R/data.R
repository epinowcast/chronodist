.missing_date <- -100000L

#' Prepare a multi-event line list for the `chronodist` model
#'
#' Converts a line list with one row per individual and one date column per
#' event into an `epidist_chronodist_model` object for [epidist::epidist()].
#'
#' Dates are stored relative to each individual's earliest recorded date, and
#' the observation time relative to the same anchor. Individuals with no
#' recorded date are dropped, as they cannot appear in a line list.
#'
#' Whether `obs_time` is given sets the observation model, as the
#' observation time does in the `epidist` marginal model.
#'
#' With `obs_time` given an event with no recorded date is either missing,
#' with probability `pmiss`, or has not happened yet by `obs_time`. Recorded
#' dates, correct or not, must be on or before `obs_time`. This corrects the
#' right truncation of every delay. Truncation has no effect on individuals
#' whose dates are long before `obs_time`, so the same model suits a line
#' list extracted during an outbreak or long after it. The line
#' list is assumed to include individuals whose root event (for example
#' onset) has happened. A line list defined by a later event, such as a
#' hospital line list entered at admission, is also truncated on that
#' event. Give it as `entry` and each individual's likelihood is divided by
#' the probability that their entry event happened by `obs_time`. That
#' probability averages over a root event prior spanning `date_min` to
#' `obs_time` (flat, or growing with `primary = "expgrowth"`), so set
#' `date_min` to the start of the outbreak or of reporting. As individuals
#' with no recorded date are dropped, each likelihood is also
#' conditioned on at least one recorded date. It is divided by the
#' probability, under the same root prior, that the entry event happened by
#' `obs_time` and at least one date is recorded.
#'
#' With `obs_time = NULL` (the default) every event in an individual's
#' pathway is assumed to have happened, and every unrecorded date is treated
#' as missing at random, as in `chronofix`. There is no truncation and no
#' `pmiss`. Erroneous dates can fall up to the latest recorded date. `entry`
#' and `pmiss_by_event` need `obs_time`.
#'
#' By default one `pmiss` applies to every event. With `pmiss_by_event = TRUE`
#' each event gets its own missingness probability, named `pmiss` followed
#' by the lower case letters of the event name (for example `pmissonset` and
#' `pmissdeath`). Each takes its own formula, such as `pmissdeath ~ site`.
#'
#' Each model type has default priors for its extra parameters, set by
#' [epidist::epidist_model_prior()]. The error probability `perror` has a
#' `normal(-3, 1.5)` prior on its logit intercept in both types. In real time
#' each missingness probability has a `normal(-2, 1.5)` prior on its logit
#' intercept. With `primary = "expgrowth"` the growth rate `pgrowth` has a
#' `normal(0, 0.1)` prior on its intercept. Change any of them with the
#' `prior` argument of [epidist::epidist()].
#'
#' @param data A data frame with one row per individual.
#' @param delays A [chronodist_delays()] object.
#' @param pathway Optional name of a column giving each individual's
#'   pathway. Its values must match the pathways in `delays`. The pathway is
#'   assumed known. In real time this means a pathway must not encode an
#'   outcome that has not happened yet. The column is kept, so it can also be
#'   used in formulas.
#' @param obs_time The date the line list was extracted, or the name of a
#'   column of per-row extraction dates. It truncates every event and adds
#'   `pmiss`. `NULL` (the default) for no truncation, with unrecorded dates
#'   missing at random. See Details.
#' @param date_min The earliest date an erroneous date can take. Defaults to
#'   the earliest recorded date. Erroneous dates are uniform over
#'   `date_min` to the latest `obs_time`, or to the latest recorded date
#'   when `obs_time` is `NULL`.
#' @param max_delay Maximum length of every delay in days. Delays are
#'   truncated to `0` to `max_delay - 1` days.
#' @param entry Optional name of the event that puts an individual in the line
#'   list. It must be in every pathway. `NULL` (the default) or the root
#'   event means the line list is defined by the root event. Needs
#'   `obs_time`.
#' @param pmiss_by_event Logical. Whether each event has its own missingness
#'   probability rather than one shared by every event. Needs `obs_time`.
#' @param primary The distribution of each primary event within its day, and
#'   the prior on the date of an unrecorded root event. `"uniform"` (the
#'   default) or `"expgrowth"`, which adds the growth rate `pgrowth` as a
#'   distributional parameter.
#' @param id Optional name of an identifier column, carried through.
#' @return A data frame of class `epidist_chronodist_model`.
#' @family data
#' @export
#' @examples
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", NA)),
#'   report = as.Date(c("2025-01-04", "2025-01-06")),
#'   hosp = as.Date(c(NA, "2025-01-05"))
#' )
#' # With obs_time: unrecorded events may not have happened by then
#' as_epidist_chronodist_model(ll, delays, obs_time = as.Date("2025-01-10"))
#' # Without: every event has happened and unrecorded dates are missing
#' as_epidist_chronodist_model(ll, delays)
as_epidist_chronodist_model <- function(data, delays,
                                        pathway = NULL, obs_time = NULL,
                                        date_min = NULL, max_delay = 30,
                                        pmiss_by_event = FALSE, entry = NULL,
                                        primary = c("uniform", "expgrowth"),
                                        id = NULL) {
  checkmate::assert_data_frame(data, min.rows = 1)
  checkmate::assert_class(delays, "chronodist_delays")
  checkmate::assert_count(max_delay, positive = TRUE)
  real_time <- !is.null(obs_time)
  checkmate::assert_flag(pmiss_by_event)
  if (pmiss_by_event && !real_time) {
    cli::cli_abort("{.arg pmiss_by_event} needs {.arg obs_time}.")
  }
  primary <- match.arg(primary)
  st <- .delay_structure(delays)
  if (pmiss_by_event) .cd_pmiss_dpars(st$events)
  entry <- .cd_check_entry(entry, st, real_time)
  events <- st$events
  checkmate::assert_names(names(data), must.include = events)
  dates <- lapply(data[events], as.Date)
  date_mat <- vapply(dates, as.integer, integer(nrow(data)))
  date_mat <- matrix(date_mat, nrow = nrow(data), dimnames = list(NULL, events))

  if (is.null(pathway)) {
    if (length(st$pathways) != 1) {
      cli::cli_abort(paste(
        "{.arg delays} has several pathways, so {.arg pathway} must be",
        "supplied."
      ))
    }
    grp <- rep(st$pathways, nrow(data))
  } else {
    checkmate::assert_names(names(data), must.include = pathway)
    grp <- as.character(data[[pathway]])
  }
  g <- match(grp, st$pathways)
  if (anyNA(g)) {
    cli::cli_abort(
      "Pathways {.val {unique(grp[is.na(g)])}} are not in {.arg delays}."
    )
  }
  inactive <- !is.na(date_mat) & st$active[g, , drop = FALSE] == 0L
  if (any(inactive)) {
    cli::cli_abort(c(
      "Some individuals have dates for events not in their pathway.",
      x = "{sum(rowSums(inactive) > 0)} row{?s} affected."
    ))
  }
  n_obs <- rowSums(!is.na(date_mat))
  if (any(n_obs == 0)) {
    cli::cli_inform(
      "Dropping {sum(n_obs == 0)} row{?s} with no recorded dates."
    )
  }
  keep <- n_obs > 0
  row_obs <- .cd_obs_time(obs_time, data, date_mat)
  if (any(date_mat > row_obs, na.rm = TRUE)) {
    cli::cli_abort("Recorded dates must be on or before {.arg obs_time}.")
  }
  obs_time <- max(row_obs)
  date_min <- if (is.null(date_min)) {
    min(date_mat, na.rm = TRUE)
  } else {
    as.integer(as.Date(date_min))
  }

  out <- data[keep, setdiff(names(data), events), drop = FALSE]
  date_mat <- date_mat[keep, , drop = FALSE]
  g <- g[keep]
  row_obs <- row_obs[keep]
  anchor <- apply(date_mat, 1, min, na.rm = TRUE)
  rel <- date_mat - anchor
  max_rel <- apply(rel, 1, max, na.rm = TRUE)
  depth <- st$depth[g]
  # Beyond this every true date the likelihood sums over is before the
  # observation time, so it makes no difference. Capping it lets rows with
  # the same pattern be aggregated, and keeps their sum over the root's
  # date in constant runs.
  no_trunc <- max_rel + 2L * depth * max_delay
  tobs <- row_obs - anchor
  out$.anchor <- as.Date(anchor)
  out$.obs_time <- as.Date(row_obs)
  out$cd_pathway <- g
  out$cd_tobs <- as.integer(if (real_time) pmin(tobs, no_trunc) else no_trunc)
  growth <- primary == "expgrowth"
  out$cd_tref <- if (growth) as.integer(tobs) else 0L
  has_window <- growth || real_time
  out$cd_win <- if (has_window) as.integer(row_obs - date_min + 1L) else 1L
  rel[is.na(rel)] <- .missing_date
  for (e in seq_along(events)) {
    out[[paste0("cd_d", e)]] <- as.integer(rel[, e])
  }
  out$cd_stratum <- 1L
  out$y <- as.integer(n_obs[keep])
  out$n <- 1
  if (!is.null(id)) out$.id <- data[[id]][keep]
  rownames(out) <- NULL

  attr(out, "delays") <- delays
  attr(out, "structure") <- st
  attr(out, "obs_time") <- as.Date(obs_time)
  attr(out, "date_min") <- as.Date(date_min)
  attr(out, "n_err_days") <- obs_time - date_min + 1L
  attr(out, "max_delay") <- as.integer(max_delay)
  attr(out, "real_time") <- real_time
  attr(out, "pmiss_by_event") <- pmiss_by_event
  attr(out, "entry") <- entry
  attr(out, "primary") <- primary
  class(out) <- c("epidist_chronodist_model", "data.frame")
  epidist::assert_epidist(out)
  return(out)
}

#' Observation time of each row of a line list
#' @param obs_time `NULL`, a date, or the name of a column of `data`.
#' @param data The line list.
#' @param date_mat Matrix of recorded dates as integers.
#' @return An integer vector with one observation time per row. With
#'   `obs_time = NULL` every row gets the latest recorded date.
#' @keywords internal
.cd_obs_time <- function(obs_time, data, date_mat) {
  n <- nrow(data)
  if (is.null(obs_time)) {
    return(rep(max(date_mat, na.rm = TRUE), n))
  }
  if (is.character(obs_time) && length(obs_time) == 1 &&
    obs_time %in% names(data)) {
    out <- as.integer(as.Date(data[[obs_time]]))
    if (anyNA(out)) {
      cli::cli_abort("Column {.val {obs_time}} has missing dates.")
    }
    return(out)
  }
  checkmate::assert_scalar(obs_time)
  return(rep(as.integer(as.Date(obs_time)), n))
}

#' Check the entry event of a line list
#' @param entry `NULL` or an event name.
#' @param st The tree structure from [.delay_structure()].
#' @param real_time Whether the fit is in real time.
#' @return `NULL` when the line list is defined by the root event of every
#'   pathway, otherwise `entry`.
#' @keywords internal
.cd_check_entry <- function(entry, st, real_time) {
  if (is.null(entry)) {
    return(NULL)
  }
  checkmate::assert_string(entry)
  e <- match(entry, st$events)
  if (is.na(e)) {
    cli::cli_abort(
      "{.arg entry} must be one of the events: {.val {st$events}}."
    )
  }
  if (any(st$active[, e] == 0L)) {
    cli::cli_abort(
      "{.arg entry} must be an event in every pathway."
    )
  }
  if (all(st$order[, 1] == e)) {
    return(NULL)
  }
  if (!real_time) {
    cli::cli_abort("{.arg entry} needs {.arg obs_time}.")
  }
  return(entry)
}

#' Index of the entry event
#' @param data An `epidist_chronodist_model`.
#' @return The entry event's index, or `0` when the line list is defined by
#'   the root event.
#' @keywords internal
.cd_entry_index <- function(data) {
  entry <- attr(data, "entry")
  if (is.null(entry)) {
    return(0L)
  }
  return(match(entry, attr(data, "structure")$events))
}

#' Columns the `chronodist` model passes to Stan
#' @param data An `epidist_chronodist_model`.
#' @return Character vector of column names.
#' @keywords internal
.cd_vint_cols <- function(data) {
  n_e <- length(attr(data, "structure")$events)
  return(c(
    "cd_pathway", "cd_tobs", "cd_tref", "cd_win",
    paste0("cd_d", seq_len(n_e)), "cd_stratum"
  ))
}

#' @method assert_epidist epidist_chronodist_model
#' @importFrom epidist assert_epidist
#' @export
assert_epidist.epidist_chronodist_model <- function(data, ...) {
  checkmate::assert_data_frame(data)
  checkmate::assert_names(names(data), must.include = c(
    .cd_vint_cols(data), "y", "n"
  ))
  for (col in .cd_vint_cols(data)) {
    checkmate::assert_integerish(data[[col]], any.missing = FALSE)
  }
  checkmate::assert_numeric(data$n, lower = 0)
  return(invisible(NULL))
}

#' Check if an object is an `epidist_chronodist_model`
#' @param data An object.
#' @return A logical.
#' @family data
#' @export
is_epidist_chronodist_model <- function(data) {
  return(inherits(data, "epidist_chronodist_model"))
}
