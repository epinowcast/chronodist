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
#' With `real_time = TRUE` (the default) an event with no recorded date is
#' either missing, with probability `pmiss`, or has not happened yet by
#' `obs_time`. Recorded dates, correct or not, must be on or before
#' `obs_time`. This corrects the right truncation of every delay. The line
#' list is assumed to include individuals whose root event (for example
#' onset) has happened. A line list defined by a later event, such as a
#' hospital line list entered at admission, is also truncated on that
#' event. Give it as `entry` and each individual's likelihood is divided by
#' the probability that their entry event happened by `obs_time`. That
#' probability averages over a root event prior spanning `date_min` to
#' `obs_time` (flat, or growing with `primary = "expgrowth"`), so set
#' `date_min` to the start of the outbreak or of reporting. With
#' `real_time = FALSE` every unrecorded date is
#' treated as missing at random, as in `chronofix`, and `pmiss` is dropped.
#'
#' Outcomes such as death are often not known in real time, so a pathway
#' that encodes one cannot be given as data. With `branches`, an individual
#' with an `NA` pathway follows the first branch with probability `prob`
#' and the second otherwise, as the case fatality ratio does in `cfrnow`.
#' `prob` is a distributional parameter with a logit link, so it takes a
#' formula (`prob ~ age`). A recorded date for an event in only one branch,
#' such as a death, fixes the branch. Otherwise the likelihood sums over
#' both. Individuals given a branch as their pathway contribute `prob` or
#' `1 - prob` too.
#'
#' By default one `pmiss` applies to every event. With `pmiss_by_event = TRUE`
#' each event gets its own missingness probability, named `pmiss` followed
#' by the lower case letters of the event name (for example `pmissonset` and
#' `pmissdeath`). Each takes its own formula, such as `pmissdeath ~ site`.
#'
#' @param data A data frame with one row per individual.
#' @param delays A [chronodist_delays()] object.
#' @param pathway Optional name of a column giving each individual's
#'   pathway. Its values must match the pathways in `delays`. A known
#'   pathway must not encode an outcome that has not happened yet; use `NA`
#'   and `branches` for those. The column is kept, so it can also be used in
#'   formulas.
#' @param obs_time The date the line list was extracted. Defaults to the
#'   latest recorded date.
#' @param date_min The earliest date an erroneous date can take. Defaults to
#'   the earliest recorded date. Erroneous dates are uniform over
#'   `date_min` to `obs_time`.
#' @param max_delay Maximum length of every delay in days. Delays are
#'   truncated to `0` to `max_delay - 1` days.
#' @param real_time Logical. Whether to model unrecorded events as possibly
#'   not yet happened. See Details.
#' @param entry Optional name of the event that puts an individual in the line
#'   list. It must be in every pathway. `NULL` (the default) or the root
#'   event means the line list is defined by the root event. Real time only.
#' @param branches Optional names of two pathways that are alternative
#'   outcomes, such as `c("hosp_dead", "hosp_alive")`. Individuals whose
#'   `pathway` is `NA` (or every individual when `pathway` is `NULL`) follow
#'   one of them. See Details.
#' @param pmiss_by_event Logical. Whether each event has its own missingness
#'   probability rather than one shared by every event. Real time only.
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
#' as_epidist_chronodist_model(ll, delays, obs_time = as.Date("2025-01-10"))
as_epidist_chronodist_model <- function(data, delays, pathway = NULL,
                                        obs_time = NULL, date_min = NULL,
                                        max_delay = 30, real_time = TRUE,
                                        pmiss_by_event = FALSE, entry = NULL,
                                        branches = NULL,
                                        primary = c("uniform", "expgrowth"),
                                        id = NULL) {
  checkmate::assert_data_frame(data, min.rows = 1)
  checkmate::assert_class(delays, "chronodist_delays")
  checkmate::assert_count(max_delay, positive = TRUE)
  checkmate::assert_flag(real_time)
  checkmate::assert_flag(pmiss_by_event)
  if (pmiss_by_event && !real_time) {
    cli::cli_abort(
      "{.arg pmiss_by_event} needs {.code real_time = TRUE}."
    )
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

  branches <- .cd_check_branches(branches, st)
  if (is.null(pathway)) {
    if (length(st$pathways) != 1 && is.null(branches)) {
      cli::cli_abort(paste(
        "{.arg delays} has several pathways, so {.arg pathway} must be",
        "supplied."
      ))
    }
    grp <- if (is.null(branches)) {
      rep(st$pathways, nrow(data))
    } else {
      rep(NA_character_, nrow(data))
    }
  } else {
    checkmate::assert_names(names(data), must.include = pathway)
    grp <- as.character(data[[pathway]])
  }
  resolved <- .cd_resolve_branches(grp, date_mat, st, branches)
  g <- resolved$g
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
  obs_time <- if (is.null(obs_time)) {
    max(date_mat, na.rm = TRUE)
  } else {
    as.integer(as.Date(obs_time))
  }
  if (any(date_mat > obs_time, na.rm = TRUE)) {
    cli::cli_abort("Recorded dates must be on or before {.arg obs_time}.")
  }
  date_min <- if (is.null(date_min)) {
    min(date_mat, na.rm = TRUE)
  } else {
    as.integer(as.Date(date_min))
  }

  out <- data[keep, setdiff(names(data), events), drop = FALSE]
  date_mat <- date_mat[keep, , drop = FALSE]
  g <- g[keep]
  anchor <- apply(date_mat, 1, min, na.rm = TRUE)
  rel <- date_mat - anchor
  max_rel <- apply(rel, 1, max, na.rm = TRUE)
  depth <- st$depth[g]
  # Beyond this the observation time makes no difference, so capping it
  # lets rows with the same pattern be aggregated.
  no_trunc <- max_rel + (depth + 1L) * max_delay
  tobs <- obs_time - anchor
  out$.anchor <- as.Date(anchor)
  out$cd_pathway <- g
  out$cd_tobs <- as.integer(if (real_time) pmin(tobs, no_trunc) else no_trunc)
  growth <- primary == "expgrowth"
  out$cd_tref <- if (growth) as.integer(tobs) else 0L
  has_window <- growth || !is.null(entry)
  out$cd_win <- if (has_window) as.integer(obs_time - date_min + 1L) else 1L
  rel[is.na(rel)] <- .missing_date
  for (e in seq_along(events)) {
    out[[paste0("cd_d", e)]] <- as.integer(rel[, e])
  }
  out$cd_stratum <- 1L
  out$cd_branch <- resolved$branch[keep]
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
  attr(out, "branches") <- branches
  attr(out, "primary") <- primary
  class(out) <- c("epidist_chronodist_model", "data.frame")
  epidist::assert_epidist(out)
  return(out)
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
    cli::cli_abort("{.arg entry} needs {.code real_time = TRUE}.")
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

#' Check the outcome branches
#' @param branches `NULL` or two pathway names.
#' @param st The tree structure from [.delay_structure()].
#' @return `branches`.
#' @keywords internal
.cd_check_branches <- function(branches, st) {
  if (is.null(branches)) {
    return(NULL)
  }
  checkmate::assert_character(branches, len = 2, any.missing = FALSE)
  if (anyDuplicated(branches) || !all(branches %in% st$pathways)) {
    cli::cli_abort(c(
      "{.arg branches} must be two different pathways in {.arg delays}.",
      i = "The pathways are {.val {st$pathways}}."
    ))
  }
  return(branches)
}

#' Resolve each individual's pathway and outcome branch
#'
#' Individuals with a known pathway keep it. Those whose pathway is `NA`
#' follow one of the two `branches`: if their recorded dates fit only one
#' branch, it is fixed (for example a recorded death fixes a fatal branch),
#' otherwise their branch is latent.
#'
#' @param grp Pathway of each individual, `NA` where unknown.
#' @param date_mat Matrix of recorded dates, individuals by events.
#' @param st The tree structure from [.delay_structure()].
#' @param branches `NULL` or two pathway names.
#' @return A list with `g`, the pathway index (the first branch for a latent
#'   one, `NA` for an unknown pathway without branches), and `branch`: 0 for
#'   a pathway outside the branches, 1 or 2 for a known branch and 3 for a
#'   latent one.
#' @keywords internal
.cd_resolve_branches <- function(grp, date_mat, st, branches) {
  g <- match(grp, st$pathways)
  branch <- integer(length(grp))
  if (is.null(branches)) {
    return(list(g = g, branch = branch))
  }
  bg <- match(branches, st$pathways)
  known <- !is.na(g)
  branch[known] <- match(g[known], bg, nomatch = 0L)
  unk <- which(is.na(grp))
  if (length(unk) > 0) {
    rec <- !is.na(date_mat[unk, , drop = FALSE])
    fits <- vapply(bg, function(b) {
      return(rowSums(rec & matrix(
        st$active[b, ] == 0L, nrow(rec), ncol(rec),
        byrow = TRUE
      )) == 0)
    }, logical(length(unk)))
    fits <- matrix(fits, ncol = 2)
    if (any(rowSums(fits) == 0)) {
      cli::cli_abort(c(
        "Some individuals with no pathway have dates that fit neither branch.",
        x = "{sum(rowSums(fits) == 0)} row{?s} affected."
      ))
    }
    branch[unk] <- 2L - fits[, 1] + 2L * (fits[, 1] & fits[, 2])
    g[unk] <- bg[ifelse(branch[unk] == 2L, 2L, 1L)]
  }
  return(list(g = g, branch = branch))
}

#' Pathway indices of the outcome branches
#' @param data An `epidist_chronodist_model`.
#' @return Two pathway indices, `c(1, 1)` without branches (unused then).
#' @keywords internal
.cd_branch_index <- function(data) {
  branches <- attr(data, "branches")
  if (is.null(branches)) {
    return(c(1L, 1L))
  }
  return(match(branches, attr(data, "structure")$pathways))
}

#' Columns the `chronodist` model passes to Stan
#' @param data An `epidist_chronodist_model`.
#' @return Character vector of column names.
#' @keywords internal
.cd_vint_cols <- function(data) {
  n_e <- length(attr(data, "structure")$events)
  return(c(
    "cd_pathway", "cd_tobs", "cd_tref", "cd_win",
    paste0("cd_d", seq_len(n_e)), "cd_stratum", "cd_branch"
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
