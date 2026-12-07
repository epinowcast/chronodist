# A missing date is stored as this in the `cd_d*` columns, so they stay
# integer and can be passed to Stan.
.cd_missing_date <- -100000L

#' Prepare a multi-event line list for the `chronodist` model
#'
#' Converts a line list with one row per individual and one date column per
#' event into an `epidist_chronodist_model` object for [epidist::epidist()].
#'
#' Individuals with no recorded date are dropped, as they cannot appear in a
#' line list.
#'
#' Every row has an observation time, as in
#' [epidist::as_epidist_marginal_model()].
#' By default it is the latest recorded date.
#' - An unrecorded event is missing, with probability `pmiss`, or has not
#'   happened by the observation time.
#' - Recorded dates must be on or before the observation time.
#' - This corrects the right truncation of every delay.
#' - Each likelihood is conditioned on at least one recorded date.
#' - With `entry`, each likelihood is also conditioned on the entry event
#'   having happened by the observation time. Use it for a line list defined
#'   by a later event, such as hospital admission.
#' - Use `obs_time = Inf` to fit without truncation.
#'
#' Each delay has its own maximum. By default it is `obs_time_threshold`
#' times the delay's longest recorded value, plus one day, as
#' [epidist::as_epidist_marginal_model()] treats observation times beyond
#' that as having no truncation. The longest recorded value is the 95th
#' percentile of the delay between recorded dates, so that a few wrong dates
#' do not set it. Wrong dates can still be common enough to reach that
#' percentile. A wrong date falls anywhere in the window, so it makes a
#' delay negative about as often as it makes it long, while a true delay is
#' never negative. So each negative recorded delay is taken to stand for one
#' long delay from a wrong date. The percentile is then taken without as
#' many of the longest recorded delays as there are negative ones, unless
#' negative delays are at least as many as the others. A line list with no
#' negative delays keeps all of its long delays, as these are then more
#' likely to be true. A delay with no recorded pair of dates takes
#' the largest
#' maximum of the others. This default is a heuristic from the recorded
#' delays. In real time the recorded delays are truncated, so the default is
#' shorter than the true delays need. Delays longer than their maximum less
#' one day are read as wrong dates. So set `max_delay` for any delay you
#' expect to be longer than the line list shows. A value for each delay lets
#' you raise one delay without slowing the others. Lower a value to fit
#' faster.
#'
#' As in [epidist::as_epidist_marginal_model()], a row is treated as not
#' truncated when its observation time is at least its pathway's reach after
#' its latest recorded date. The reach is the longest sum along a path of
#' each delay's `max_delay` less one day. A message reports how many rows
#' this applies to. Unlike `epidist`, `obs_time_threshold` scales each
#' delay's 95th percentile rather than the longest delay, and each delay is
#' also capped at its `max_delay` because the likelihood sums over a daily
#' grid. So treating these rows as not truncated does not change the
#' likelihood.
#'
#' Every event shares one error probability, `perror`, and one missingness
#' probability, `pmiss`. Each event adds an offset to each on the logit
#' scale, named `perror` or `pmiss` followed by the lower case letters of the
#' event name (for example `pmissonset` and `perrordeath`). The probability
#' for an event is `inv_logit(pmiss + pmiss<event>)`. The `perror` and
#' `pmiss` formulas apply to every event. An offset's formula adds terms for
#' its event alone. For example, `brms::bf(mu ~ 1, pmiss ~ site,
#' pmisshosp ~ age)` gives the missingness of every event a site effect and
#' adds an age effect for hospitalisation alone. Every offset is fixed at
#' `0` unless the `formula` of [epidist::epidist()] names it. Events are
#' often missing at different rates, and a shared `pmiss` then reads
#' the extra unrecorded dates of the most often missing event as not yet
#' happened, which lengthens the delays into it. Free that event's offset
#' when this is likely.
#' A pathway with a single event cannot inform `pmiss`, so its prior alone
#' sets it there.
#'
#' When every row has `obs_time = Inf`, an unrecorded event can only be
#' missing. The `pmiss` terms then do not depend on the true dates, so
#' `pmiss` cannot move the delays, `perror` or the imputed dates. It is then
#' fixed and leaves the model, unless the formula names it or one of its
#' offsets, for example `brms::bf(mu ~ 1, pmiss ~ 1)` or
#' `brms::bf(mu ~ 1, pmisshosp ~ 1)`.
#'
#' The root event falls in the *root window*, from `date_min` to the latest
#' finite observation time, or to the latest recorded date if that is later.
#' For a row with `obs_time = Inf` the root window instead ends at the 99th
#' percentile of the first recorded dates of such rows, plus the longest
#' delay, as a root falls on or before its row's first recorded date unless
#' that date is wrong. Its wrong dates can still fall up to the latest
#' recorded date.
#'
#' By default (`primary = "curve"`) the root's date follows a curve over the
#' root window. The log of the curve is the distributional parameter
#' `lroot`, a smooth in `root_day`, the day of the window counted from zero.
#' Its default formula is `lroot ~ s(root_day, k = 3)`, with a
#' `normal(0, 1)` prior on the smooth's standard deviation (`sds`). This lets
#' the growth rate change over the window, but slowly, and keeps the fit
#' fast. For an outbreak that changes faster,
#' raise `k` through the `formula` of [epidist::epidist()], for example
#' `brms::bf(mu ~ 1, lroot ~ s(root_day, k = 10))`, or loosen the prior with
#' `brms::prior(normal(0, 2), class = "sds", dpar = "lroot")`. The `lroot`
#' formula takes any `brms` smooth in `root_day` alone. A window of one or
#' two days is too short for a curve, so the prior is then flat, as with
#' `primary = "uniform"`. The curve is normalised over the window, so only
#' its shape is estimated. A fixed curve,
#' for example from `epinowcast` or `EpiNow2`, can be given instead with
#' `root_curve`. A smooth curve adds one row per day of the window, with no
#' individuals, to the data `brms` sees. They add nothing to the likelihood
#' but are counted by `loo()` and shown by `pp_check()`.
#'
#' The default priors are on the link scale of each parameter.
#' - Delay parameters take `epidist`'s family priors. Any it leaves out take
#'   `normal(1.5, 1)` for the location and `normal(0, 1)` otherwise.
#' - `perror`: `normal(-3, 1.5)`.
#' - `errorscale` and `errorsd`, with an error kernel: `normal(log(3), 0.5)`.
#' - Each mixing weight of an error mixture: `logistic(0, 1)`, as in `brms`.
#' - `pmiss`, when some row is truncated or the formula names it:
#'   `normal(-2, 1.5)`.
#' - Each `perror<event>` and `pmiss<event>` offset named by the formula:
#'   `normal(0, 1)`, which shrinks the event towards the shared value.
#' - `pgrowth`: `normal(0, 0.25)`, as in `epidist`.
#' - The standard deviation of the root curve smooth: `normal(0, 1)`.
#'
#' See them with [epidist::epidist_prior()] and change them with the `prior`
#' argument of [epidist::epidist()].
#'
#' @param data A data frame with one row per individual.
#' @param delays A [chronodist_delays()] object.
#' @param pathway Optional name of a column giving each individual's
#'   pathway. Its values must match the pathways in `delays`. The pathway is
#'   assumed known, so it must not encode an outcome that may not have
#'   happened by the observation time. The column is kept, so it can also be
#'   used in formulas.
#' @param obs_time The date the line list was extracted, or the name of a
#'   column of per-row extraction dates. `NULL` (the default) uses the latest
#'   recorded date. `Inf`, for all rows or for some rows of a column, is no
#'   right truncation. See Details.
#' @param date_min The earliest date an erroneous date can take, and the
#'   first day of the root window (see Details). Defaults to the earliest
#'   recorded date less the longest sum of maximum delays along a path, the
#'   furthest a root can fall before a recorded date. This widens the range
#'   of wrong dates beyond the recorded dates. Erroneous dates are uniform over
#'   `date_min` to the row's observation time, or to the latest recorded
#'   date when that is `Inf`.
#' @param max_delay Maximum length of each delay in days. A delay is
#'   truncated to `0` to `max_delay - 1` days. One number for every delay,
#'   or a vector named by the delay names of `delays` with one for each.
#'   `NULL` (the default) sets each from its recorded delays. It also sets
#'   when a row is treated as not truncated (see Details).
#' @param obs_time_threshold Ratio of the default `max_delay` of each delay
#'   to its longest recorded value, as in
#'   [epidist::as_epidist_marginal_model()]. Must be finite and at least 1.
#'   Default is 2. Through the default `max_delay` it also sets when a row
#'   is treated as not truncated (see Details). Not used when `max_delay`
#'   is given.
#' @param entry Optional name of the event that puts an individual in the line
#'   list. It must be in every pathway. `NULL` (the default) means an
#'   individual enters the line list at their first recorded date, which
#'   suits a line list that adds events as they are reported. The root event
#'   is the same, as any recorded date means the root has happened. Give a
#'   later event, such as `"hosp"`, for a line list defined by that event.
#' @param primary The distribution of each primary event within its day, and
#'   the prior on the date of the root event. `"curve"` (the default) is
#'   uniform within the day, with a smooth root curve over calendar time as
#'   the prior on the root's date. `"uniform"` is uniform within the day
#'   with a flat prior on the root's date, the prior of `chronofix`.
#'   `"expgrowth"` adds the growth rate `pgrowth` as a distributional
#'   parameter for both. See Details.
#' @param root_curve Optional fixed root curve, a data frame with columns
#'   `date` and `incidence` covering every day of the root window, for
#'   example from `epinowcast` or `EpiNow2`. It replaces the smooth curve of
#'   `primary = "curve"`, so `primary` must be `"curve"`. See Details.
#' @param id Optional name of an identifier column, carried through.
#' @return A data frame of class `epidist_chronodist_model`.
#' @family chronodist_model
#' @export
#' @examples
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", NA)),
#'   report = as.Date(c("2025-01-04", "2025-01-06")),
#'   hosp = as.Date(c(NA, "2025-01-05"))
#' )
#' # Observed up to the latest recorded date
#' as_epidist_chronodist_model(ll, delays)
#' # Observed up to a later date
#' as_epidist_chronodist_model(ll, delays, obs_time = as.Date("2025-01-10"))
#' # No right truncation
#' as_epidist_chronodist_model(ll, delays, obs_time = Inf)
as_epidist_chronodist_model <- function(data, delays,
                                        pathway = NULL, obs_time = NULL,
                                        date_min = NULL, max_delay = NULL,
                                        obs_time_threshold = 2,
                                        entry = NULL,
                                        primary = c(
                                          "curve", "uniform", "expgrowth"
                                        ),
                                        root_curve = NULL, id = NULL) {
  checkmate::assert_data_frame(data, min.rows = 1)
  checkmate::assert_class(delays, "chronodist_delays")
  checkmate::assert_number(obs_time_threshold, lower = 1, finite = TRUE)
  checkmate::assert_character(primary)
  primary <- match.arg(primary)
  checkmate::assert_data_frame(root_curve, null.ok = TRUE)
  if (!is.null(root_curve) && primary != "curve") {
    cli::cli_abort(
      "{.arg root_curve} replaces the curve of {.code primary = \"curve\"},
      so it needs that {.arg primary}."
    )
  }
  st <- .cd_delay_structure(delays)
  .cd_offset_dpars(st$events)
  entry <- .cd_check_entry(entry, st)
  checkmate::assert_names(names(data), must.include = st$events)
  date_mat <- .cd_date_matrix(data, st$events)
  g <- .cd_resolve_pathway(data, pathway, st, date_mat)
  n_obs <- rowSums(!is.na(date_mat))
  if (any(n_obs == 0)) {
    cli::cli_inform(
      "Dropping {sum(n_obs == 0)} row{?s} with no recorded dates."
    )
  }
  keep <- n_obs > 0
  data <- data[keep, , drop = FALSE]
  date_mat <- date_mat[keep, , drop = FALSE]
  g <- g[keep]
  max_delay <- if (is.null(max_delay)) {
    .cd_default_max_delay(date_mat, g, st, obs_time_threshold, delays$name)
  } else {
    .cd_check_max_delay(max_delay, delays$name)
  }
  win <- .cd_root_window(
    data, date_mat, obs_time, date_min, max(.cd_path_limit(st, max_delay)),
    max(max_delay) - 1L
  )
  # A smooth needs at least three days in the window.
  if (primary == "curve" && is.null(root_curve) &&
    win$root_end - win$start + 1L < 3L) {
    cli::cli_inform(
      "The root window is too short for a curve, so the root prior is flat."
    )
    primary <- "uniform"
  }
  out <- .cd_model_columns(
    data, date_mat, g, win,
    smooth = primary == "curve" && is.null(root_curve)
  )
  dmat <- as.matrix(out[paste0("cd_d", seq_along(st$events))])
  untrunc <- .cd_row_far(dmat, g, out$cd_tobs, st, max_delay) > 0L &
    !.cd_is_inf(out$cd_tobs)
  if (any(untrunc)) {
    msg <- c(
      "Treating {sum(untrunc)} row{?s} as not truncated, as their
      observation time is at least their pathway's reach after their latest
      recorded date.",
      "This does not change the likelihood, as no delay is longer than its
      {.arg max_delay}.",
      "Raise {.arg max_delay} to treat fewer rows this way."
    )
    cli::cli_inform(stats::setNames(msg, rep("i", 3)))
  }
  if (!is.null(id)) out$.id <- data[[id]]

  attr(out, "delays") <- delays
  attr(out, "structure") <- st
  attr(out, "obs_time") <- as.Date(win$end)
  attr(out, "date_min") <- as.Date(win$start)
  attr(out, "max_delay") <- max_delay
  attr(out, "entry") <- entry
  attr(out, "primary") <- primary
  if (primary == "curve") {
    attr(out, "cd_W") <- as.integer(win$root_end - win$start + 1L)
  }
  if (!is.null(root_curve)) {
    attr(out, "root_lq") <- .cd_fixed_curve(
      root_curve, win$start, win$root_end
    )
  }
  out <- new_epidist_chronodist_model(out)
  epidist::assert_epidist(out)
  return(out)
}

#' Build `newdata` for the `chronodist` model
#'
#' The `chronodist` method of [epidist::epidist_newdata()]. It expands the
#' variables given in `...` into a grid, as [tidyr::expand()] does, and
#' copies the model's own columns from the first row of `data`, with a
#' weight `n` of one. Pass the result as `newdata` to
#' [chronodist_prob_draws()].
#'
#' @param data An `epidist_chronodist_model` from
#'   [as_epidist_chronodist_model()].
#' @param ... Variables to expand into a grid, passed to [tidyr::expand()].
#'   Supply the variables used in the model's formulas. Supply none for an
#'   intercept-only model.
#' @return A `tibble` of `newdata` ready to predict from.
#' @family chronodist_model
#' @method epidist_newdata epidist_chronodist_model
#' @importFrom epidist epidist_newdata
#' @export
#' @examples
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", NA)),
#'   report = as.Date(c("2025-01-04", "2025-01-06")),
#'   hosp = as.Date(c(NA, "2025-01-05")),
#'   site = c("a", "b")
#' )
#' data <- as_epidist_chronodist_model(ll, delays)
#' epidist::epidist_newdata(data)
#' epidist::epidist_newdata(data, site)
epidist_newdata.epidist_chronodist_model <- function(data, ...) {
  out <- tidyr::expand(as.data.frame(data), ...)
  own <- c(
    ".anchor", ".obs_time", .cd_vint_cols(attr(data, "structure")),
    "root_day", "y"
  )
  own <- setdiff(intersect(own, names(data)), names(out))
  for (col in own) {
    out[[col]] <- rep(data[[col]][1], nrow(out))
  }
  out$n <- 1
  return(out)
}

#' Class constructor for `epidist_chronodist_model` objects
#'
#' Sets the class only. [as_epidist_chronodist_model()] builds the columns
#' and attributes the model needs, so use it to prepare a line list.
#'
#' @param data A data frame to convert.
#' @return An object of class `epidist_chronodist_model`.
#' @family chronodist_model
#' @export
#' @examples
#' delays <- chronodist_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' data <- as_epidist_chronodist_model(ll, delays)
#' # Restore the class after an operation that drops it
#' new_epidist_chronodist_model(as.data.frame(data))
new_epidist_chronodist_model <- function(data) {
  checkmate::assert_data_frame(data)
  class(data) <- c("epidist_chronodist_model", "data.frame")
  return(data)
}

#' Recorded dates of a line list as an integer matrix
#' @param data The line list.
#' @param events Event names, which are columns of `data`.
#' @return An integer matrix with one row per individual and one column per
#'   event, `NA` where unrecorded.
#' @keywords internal
.cd_date_matrix <- function(data, events) {
  date_mat <- vapply(
    lapply(data[events], as.Date), as.integer, integer(nrow(data))
  )
  return(matrix(date_mat, nrow = nrow(data), dimnames = list(NULL, events)))
}

#' Pathway of each individual in a line list
#'
#' Checks that every pathway is in `delays` and that nobody has a date for
#' an event outside their pathway.
#' @param data The line list.
#' @param pathway `NULL` for a single pathway, or the name of the column of
#'   `data` giving each individual's pathway.
#' @param st The tree structure from [.cd_delay_structure()].
#' @param date_mat Matrix of recorded dates from [.cd_date_matrix()].
#' @return The index of each individual's pathway in `st$pathways`.
#' @keywords internal
.cd_resolve_pathway <- function(data, pathway, st, date_mat) {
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
  return(g)
}

#' Observation times and root window of a line list
#'
#' The window runs from `date_min` to the latest finite observation time,
#' or to the latest recorded date if that is later. Wrong dates can fall on
#' any day of it. A row's root window ends at its observation time. Without
#' truncation it ends `margin` days after the 99th percentile of the rows'
#' first recorded dates, as a root falls on or before its row's first
#' recorded date unless that date is wrong. The percentile keeps a row
#' whose every date is wrong and late from moving it, and the margin
#' covers a first recorded date that is wrong and early.
#' @param data The line list, rows with no recorded date dropped.
#' @param date_mat Matrix of recorded dates from [.cd_date_matrix()].
#' @param obs_time,date_min As in [as_epidist_chronodist_model()].
#' @param reach The furthest a root can fall before a recorded date, in
#'   days.
#' @param margin Days the root window runs past the first recorded dates
#'   without truncation, the longest delay.
#' @return A list with `row_obs`, each row's observation time (`Inf` for
#'   no truncation), `inf`, whether it is `Inf`, `row_end`, the last day a
#'   row's wrong dates can fall on, `row_root_end`, the end of each row's
#'   root window, `start` and `end`, the first and last days of the whole
#'   window, and `root_end`, the last day of any root window. Days are
#'   integers since the epoch.
#' @keywords internal
.cd_root_window <- function(data, date_mat, obs_time, date_min, reach,
                            margin = 0L) {
  row_obs <- .cd_obs_time(obs_time, data, date_mat)
  if (any(date_mat > row_obs, na.rm = TRUE)) {
    cli::cli_abort("Recorded dates must be on or before {.arg obs_time}.")
  }
  inf <- is.infinite(row_obs)
  last <- as.integer(max(c(row_obs[!inf], date_mat), na.rm = TRUE))
  # By default the window starts as far before the earliest recorded date
  # as a root can fall, so no root is cut off.
  first <- if (is.null(date_min)) {
    min(date_mat, na.rm = TRUE) - reach
  } else {
    as.integer(as.Date(date_min))
  }
  if (first > min(date_mat, na.rm = TRUE)) {
    cli::cli_abort(
      "{.arg date_min} must be on or before the earliest recorded date."
    )
  }
  row_end <- as.integer(ifelse(inf, last, row_obs))
  row_root_end <- row_end
  if (any(inf)) {
    first_rec <- apply(date_mat[inf, , drop = FALSE], 1, min, na.rm = TRUE)
    inf_end <- min(
      last,
      as.integer(stats::quantile(first_rec, 0.99, type = 1)) + margin
    )
    row_root_end[inf] <- inf_end
  }
  return(list(
    row_obs = row_obs, inf = inf, row_end = row_end,
    row_root_end = as.integer(row_root_end),
    start = first, end = last, root_end = max(row_root_end)
  ))
}

#' Model columns of a line list
#'
#' Dates become days since each row's earliest recorded date (its anchor),
#' with `.cd_missing_date` where unrecorded.
#' @param data The line list, rows with no recorded date dropped.
#' @param date_mat Matrix of recorded dates from [.cd_date_matrix()].
#' @param g Pathway index of each row.
#' @param win The root window from [.cd_root_window()].
#' @param smooth Whether the root prior is a smooth curve.
#' @return A data frame with the columns of `data` that are not event
#'   dates, and the model's columns.
#' @keywords internal
.cd_model_columns <- function(data, date_mat, g, win, smooth) {
  events <- colnames(date_mat)
  out <- data[setdiff(names(data), events)]
  anchor <- apply(date_mat, 1, min, na.rm = TRUE)
  rel <- date_mat - anchor
  out$.anchor <- as.Date(anchor)
  out$.obs_time <- as.Date(win$row_obs)
  out$cd_pathway <- g
  out$cd_tobs <- as.integer(
    ifelse(win$inf, .cd_inf_time, win$row_end - anchor)
  )
  # The first day of the row's root window.
  out$cd_tref <- as.integer(win$start - anchor)
  # Days in the row's root window.
  out$cd_win <- as.integer(win$row_root_end - win$start + 1L)
  # Days from the same start a wrong date can fall on. Without truncation
  # they run past the root window.
  out$cd_ewin <- as.integer(win$row_end - win$start + 1L)
  # Rows of individuals take the first day of the window, so they add no
  # new value of `root_day` to the smooth's basis.
  if (smooth) out$root_day <- 0L
  rel[is.na(rel)] <- .cd_missing_date
  for (e in seq_along(events)) {
    out[[paste0("cd_d", e)]] <- as.integer(rel[, e])
  }
  out$cd_stratum <- 1L
  out$y <- as.integer(rowSums(!is.na(date_mat)))
  out$n <- 1
  rownames(out) <- NULL
  return(out)
}

#' Check the maximum delay of each delay
#'
#' @param max_delay One maximum delay for every delay, or a vector named by
#'   the delay names.
#' @param names The delay names.
#' @return A named integer vector with one maximum delay per delay, in the
#'   order of `names`.
#' @keywords internal
.cd_check_max_delay <- function(max_delay, names) {
  checkmate::assert_integerish(
    max_delay,
    lower = 1, any.missing = FALSE, min.len = 1
  )
  if (length(max_delay) == 1L && is.null(names(max_delay))) {
    max_delay <- stats::setNames(rep(max_delay, length(names)), names)
  }
  if (!setequal(names(max_delay), names) ||
    length(max_delay) != length(names)) {
    cli::cli_abort(c(
      "{.arg max_delay} must be one number or have one value for each
      delay, named by delay.",
      i = "The delays are {.val {names}}."
    ))
  }
  out <- as.integer(max_delay[names])
  return(stats::setNames(out, names))
}

#' Recorded delays without those likely to come from wrong dates
#'
#' A wrong date is about as likely to make a delay negative as to make it
#' long, and a true delay is never negative. So each negative delay is taken
#' to stand for one long delay from a wrong date, and as many of the longest
#' delays are dropped. With at least as many negative delays as others, the
#' recorded delays say little about which are wrong, so none is dropped.
#'
#' @param x Recorded delays in days, `NA` where a date is missing.
#' @return The non-negative delays, sorted, less as many of the longest as
#'   there are negative ones, or all of them when that would leave none.
#'   The attribute `discounted` gives how many were dropped.
#' @keywords internal
.cd_discount_wrong <- function(x) {
  x <- x[!is.na(x)]
  neg <- sum(x < 0)
  x <- sort(x[x >= 0])
  keep <- if (neg < length(x)) length(x) - neg else length(x)
  out <- x[seq_len(keep)]
  attr(out, "discounted") <- length(x) - keep
  return(out)
}

#' Default maximum delay of each delay from the recorded delays
#'
#' As described in [as_epidist_chronodist_model()].
#'
#' @param date_mat Matrix of recorded dates as integers, one column per
#'   event.
#' @param g Pathway of each row.
#' @param st The tree structure from [.cd_delay_structure()].
#' @param obs_time_threshold Ratio of the maximum delay to the longest
#'   recorded value of each delay.
#' @param names The delay names.
#' @return A named integer vector with one maximum delay per delay.
#' @keywords internal
.cd_default_max_delay <- function(date_mat, g, st, obs_time_threshold,
                                  names) {
  longest <- rep(NA_real_, length(names))
  discounted <- 0L
  for (e in seq_along(st$events)) {
    rows <- which(st$parent[cbind(g, e)] > 0L)
    p <- st$parent[cbind(g[rows], e)]
    delay <- date_mat[cbind(rows, e)] - date_mat[cbind(rows, p)]
    # Two delays can end in the same event, so each delay is kept apart.
    k <- st$pdelay[cbind(g[rows], e)]
    for (kk in unique(k)) {
      x <- .cd_discount_wrong(delay[k == kk])
      discounted <- discounted + attr(x, "discounted")
      if (length(x) > 0) {
        longest[kk] <- stats::quantile(x, 0.95, names = FALSE)
      }
    }
  }
  if (all(is.na(longest))) {
    cli::cli_abort(c(
      "No delay is recorded, so {.arg max_delay} cannot be set from the
      data.",
      i = "Give {.arg max_delay}."
    ))
  }
  filled <- names[is.na(longest)]
  longest[is.na(longest)] <- max(longest, na.rm = TRUE)
  max_delay <- stats::setNames(
    as.integer(ceiling(obs_time_threshold * longest) + 1), names
  )
  each <- paste0(names, " = ", max_delay, collapse = ", ")
  msg <- "Using {.arg max_delay} of {each} days, set from the recorded
    delays. Give {.arg max_delay} to change them, and lower them to fit
    faster."
  if (discounted > 0) {
    msg <- c(msg, i = "{discounted} of the longest recorded delay{?s}
      {?is/are} left out, as negative delays show that wrong dates likely
      give some of them.")
  }
  if (length(filled) > 0) {
    msg <- c(msg, i = "No pair of dates is recorded for {.val {filled}}, so
      {?it takes/they take} the largest of the others.")
  }
  cli::cli_inform(msg)
  return(max_delay)
}

#' A fixed root curve from an incidence curve
#'
#' @param curve A data frame with columns `date` and `incidence`, such as
#'   the median incidence by date from `epinowcast` or `EpiNow2`.
#' @param date_min,obs_time First and last day of the root window, as
#'   integers.
#' @return The log of the curve over the window, normalised over it.
#' @keywords internal
.cd_fixed_curve <- function(curve, date_min, obs_time) {
  checkmate::assert_names(names(curve), must.include = c("date", "incidence"))
  checkmate::assert_numeric(curve$incidence, any.missing = FALSE)
  days <- date_min:obs_time
  at <- match(days, as.integer(as.Date(curve$date)))
  if (anyNA(at)) {
    cli::cli_abort(c(
      "The root curve must cover every day from {.arg date_min} to the
      latest {.arg obs_time}.",
      x = "It has no value on {sum(is.na(at))} of them."
    ))
  }
  inc <- curve$incidence[at]
  if (any(inc <= 0)) {
    cli::cli_abort("The root curve must be positive on every day.")
  }
  return(log(inc) - log(sum(inc)))
}

#' Observation time of each row of a line list
#' @param obs_time `NULL`, a date, `Inf`, or the name of a column of
#'   `data`.
#' @param data The line list.
#' @param date_mat Matrix of recorded dates as integers.
#' @return A numeric vector with one observation time per row, as days
#'   since the epoch, `Inf` for no truncation. With `obs_time = NULL` every
#'   row gets the latest recorded date.
#' @keywords internal
.cd_obs_time <- function(obs_time, data, date_mat) {
  n <- nrow(data)
  if (is.null(obs_time)) {
    return(rep(max(date_mat, na.rm = TRUE), n))
  }
  if (is.character(obs_time) && length(obs_time) == 1 &&
    obs_time %in% names(data)) {
    out <- .cd_as_time(data[[obs_time]])
    if (anyNA(out)) {
      cli::cli_abort("Column {.val {obs_time}} has missing dates.")
    }
    return(out)
  }
  checkmate::assert_scalar(obs_time)
  return(rep(.cd_as_time(obs_time), n))
}

#' Dates as days since the epoch, keeping `Inf`
#' @param x Dates, or `Inf`.
#' @return A numeric vector.
#' @keywords internal
.cd_as_time <- function(x) {
  if (is.numeric(x) && !inherits(x, "Date")) {
    out <- rep(NA_real_, length(x))
    out[is.infinite(x) & x > 0] <- Inf
    fin <- is.finite(x)
    out[fin] <- as.numeric(as.Date(x[fin]))
    return(out)
  }
  return(as.numeric(as.Date(x)))
}

# Rows with `obs_time = Inf` hold this in `cd_tobs`. It is far beyond any
# date, so no event counts as not yet happened.
.cd_inf_time <- 1000000000L

#' Whether an observation time is infinite
#' @param tobs Observation times, relative or absolute.
#' @return A logical vector.
#' @keywords internal
.cd_is_inf <- function(tobs) {
  return(tobs >= .cd_inf_time)
}

#' Check the entry event of a line list
#' @param entry `NULL` or an event name.
#' @param st The tree structure from [.cd_delay_structure()].
#' @return `NULL` when the line list is defined by the root event of every
#'   pathway, otherwise `entry`.
#' @keywords internal
.cd_check_entry <- function(entry, st) {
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
  return(entry)
}

#' Index of the entry event
#' @param entry `NULL` or an event name, as returned by [.cd_check_entry()].
#' @param st The tree structure from [.cd_delay_structure()].
#' @return The entry event's index, or `0` when the line list is defined by
#'   the root event.
#' @keywords internal
.cd_entry_index <- function(entry, st) {
  if (is.null(entry)) {
    return(0L)
  }
  return(match(entry, st$events))
}

#' Columns the `chronodist` model passes to Stan
#'
#' Their order is the order of the `vint` variables in the model.
#' @param st The tree structure from [.cd_delay_structure()].
#' @return Character vector of column names.
#' @keywords internal
.cd_vint_cols <- function(st) {
  n_e <- length(st$events)
  return(c(
    "cd_pathway", "cd_tobs", "cd_tref", "cd_win", "cd_ewin",
    paste0("cd_d", seq_len(n_e)), "cd_stratum"
  ))
}

#' Check an `epidist_chronodist_model` object
#'
#' Checks that the columns the likelihood reads, `y` and `n` are present,
#' that the columns the likelihood reads are whole numbers without missing
#' values, and that `n` is not negative.
#'
#' @inheritParams epidist::assert_epidist
#' @param ... Not used.
#' @returns `NULL`, invisibly, or an error.
#' @family chronodist_model
#' @method assert_epidist epidist_chronodist_model
#' @importFrom epidist assert_epidist
#' @export
assert_epidist.epidist_chronodist_model <- function(data, ...) {
  checkmate::assert_data_frame(data)
  cols <- .cd_vint_cols(attr(data, "structure"))
  checkmate::assert_names(names(data), must.include = c(cols, "y", "n"))
  for (col in cols) {
    checkmate::assert_integerish(data[[col]], any.missing = FALSE)
  }
  checkmate::assert_numeric(data$n, lower = 0)
  return(invisible(NULL))
}

#' Check if an object is an `epidist_chronodist_model`
#' @param data An object.
#' @return A logical.
#' @family chronodist_model
#' @export
#' @examples
#' delays <- chronodist_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' is_epidist_chronodist_model(as_epidist_chronodist_model(ll, delays))
#' is_epidist_chronodist_model(ll)
is_epidist_chronodist_model <- function(data) {
  return(inherits(data, "epidist_chronodist_model"))
}
