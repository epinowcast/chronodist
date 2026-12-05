#' Simulate a multi-event line list with errors, missingness and truncation
#'
#' Simulates true event dates on the delay trees of `delays`, then records
#' them as `chronofix` does. Each daily delay is drawn with
#' [primarycensored::rpcens()] as the likelihood assumes: the earlier event
#' is uniform within its day, or follows [primarycensored::rexpgrowth()] at
#' rate `growth`, and the delay is truncated at `max_delay`. Each date that
#' has happened by `obs_time` is missing with probability `prop_missing` and
#' otherwise wrong with probability `prob_error`, in which case it is
#' replaced by a uniformly drawn date between `date_min` and `obs_time`.
#' Events after `obs_time` have not happened yet and are not recorded.
#' Individuals whose root event is after `obs_time`, or who have no recorded
#' date, are not in the line list. With an `entry` event, only individuals
#' whose entry event is on or before `obs_time` are in the line list.
#'
#' @param n Number of individuals before truncation.
#' @param delays A [chronodist_delays()] object.
#' @param mean,sd Mean and standard deviation of each delay.
#' @param start,end First and last possible dates of the root event.
#' @param growth Daily exponential growth rate of root events. It is also the
#'   growth rate of each delay's primary event within its day, as with
#'   `primary = "expgrowth"` in [as_epidist_chronodist_model()].
#' @param pathway_probs Probabilities of each pathway in `delays`.
#'   Defaults to equal.
#' @param prop_missing,prob_error Probability a date is missing, and that a
#'   recorded date is wrong. `prop_missing` may also give one probability
#'   per event, named by event or in the event order of `delays`.
#' @param obs_time The date the line list is extracted. Defaults to the
#'   latest true date, giving a retrospective line list.
#' @param date_min Earliest date an erroneous date can take. Defaults to
#'   `start`.
#' @param entry Optional name of the event that puts an individual in the
#'   line list, such as hospital admission. It must be in every pathway.
#'   `NULL` uses the root event.
#' @param max_delay Maximum length of every delay in days. Delays are
#'   truncated to `0` to `max_delay - 1` days, as in
#'   [as_epidist_chronodist_model()]. `Inf` leaves them untruncated.
#' @return A list of data frames `observed`, `true` and `error`, one row per
#'   individual in the line list, with columns `id`, `pathway` and one per
#'   event.
#' @family simulate
#' @export
#' @examples
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   50, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
#'   obs_time = as.Date("2025-02-20")
#' )
#' head(sim$observed)
simulate_chronodist <- function(n, delays, mean, sd, start, end, growth = 0,
                                pathway_probs = NULL, prop_missing = 0.2,
                                prob_error = 0.05, obs_time = NULL,
                                date_min = start, entry = NULL,
                                max_delay = 30) {
  checkmate::assert_count(n, positive = TRUE)
  checkmate::assert_number(max_delay, lower = 1)
  checkmate::assert_class(delays, "chronodist_delays")
  checkmate::assert_numeric(mean, lower = 0, len = nrow(delays))
  checkmate::assert_numeric(sd, lower = 0, len = nrow(delays))
  checkmate::assert_numeric(
    prop_missing,
    lower = 0, upper = 1, any.missing = FALSE, min.len = 1
  )
  checkmate::assert_number(prob_error, lower = 0, upper = 1)
  st <- .delay_structure(delays)
  prop_missing <- .sim_per_event(prop_missing, st$events, "prop_missing")
  start <- as.integer(as.Date(start))
  end <- as.integer(as.Date(end))
  days <- start:end
  w <- exp(growth * (days - start))
  root_day <- days[sample.int(length(days), n, replace = TRUE, prob = w)]
  if (is.null(pathway_probs)) {
    pathway_probs <- rep(1, length(st$pathways))
  }
  g <- sample.int(
    length(st$pathways), n,
    replace = TRUE, prob = pathway_probs
  )
  n_e <- length(st$events)
  true_day <- matrix(NA_real_, n, n_e, dimnames = list(NULL, st$events))
  for (gi in seq_along(st$pathways)) {
    rows <- which(g == gi)
    if (length(rows) == 0) next
    ord <- st$order[gi, st$order[gi, ] > 0]
    true_day[rows, ord[1]] <- root_day[rows]
    for (e in ord[-1]) {
      k <- st$pdelay[gi, e]
      true_day[rows, e] <- true_day[rows, st$parent[gi, e]] +
        .rdelay(
          length(rows), delays$dist[k], mean[k], sd[k], max_delay, growth
        )
    }
  }
  obs_time <- if (is.null(obs_time)) {
    max(true_day, na.rm = TRUE)
  } else {
    as.integer(as.Date(obs_time))
  }
  date_min <- as.integer(as.Date(date_min))
  happened <- !is.na(true_day) & true_day <= obs_time
  recorded <- happened &
    matrix(
      stats::runif(n * n_e) >= rep(prop_missing, each = n), n, n_e
    )
  error <- recorded & matrix(stats::runif(n * n_e) < prob_error, n, n_e)
  observed <- ifelse(recorded, true_day, NA_real_)
  for (i in which(error)) {
    repeat {
      d <- sample(date_min:obs_time, 1)
      if (d != true_day[i]) break
    }
    observed[i] <- d
  }
  error[!recorded] <- NA
  entry <- .cd_check_entry(entry, st, TRUE)
  entry_day <- if (is.null(entry)) root_day else true_day[, entry]
  keep <- entry_day <= obs_time & rowSums(recorded) > 0
  to_df <- function(m, as_date = TRUE) {
    out <- data.frame(
      id = seq_len(sum(keep)), pathway = st$pathways[g[keep]],
      stringsAsFactors = FALSE
    )
    for (e in st$events) {
      out[[e]] <- if (as_date) {
        as.Date(m[keep, e])
      } else {
        m[keep, e]
      }
    }
    return(out)
  }
  return(list(
    observed = to_df(observed),
    true = to_df(true_day),
    error = to_df(error, as_date = FALSE)
  ))
}

#' Expand a per-event simulation setting
#' @param x A single value, or one per event (named, or in event order).
#' @param events Event names.
#' @param arg Argument name, for errors.
#' @return A vector with one value per event, in event order.
#' @keywords internal
.sim_per_event <- function(x, events, arg) {
  if (length(x) == 1) {
    return(rep(x, length(events)))
  }
  if (!is.null(names(x))) {
    checkmate::assert_set_equal(names(x), events, .var.name = arg)
    return(unname(x[events]))
  }
  checkmate::assert_numeric(x, len = length(events), .var.name = arg)
  return(x)
}

#' Draw daily delays from a mean and standard deviation
#'
#' Draws double censored, truncated delays with [primarycensored::rpcens()],
#' matching the daily pmf the likelihood builds with
#' [primarycensored::dpcens()]: a primary event window and a secondary event
#' window of one day, and truncation at `max_delay`. The primary event is
#' uniform within its day, or follows [primarycensored::rexpgrowth()] when
#' `growth` is not zero.
#'
#' @param n Number of draws.
#' @param family Delay family.
#' @param mean,sd Mean and standard deviation.
#' @param max_delay Delays are truncated to `0` to `max_delay - 1` days.
#' @param growth Exponential growth rate of the primary event within its day.
#' @return An integer-valued numeric vector of delays in days.
#' @keywords internal
.rdelay <- function(n, family, mean, sd, max_delay = Inf, growth = 0) {
  sim_dist <- .cd_sim_dist(family, mean, sd)
  rprimary <- if (growth == 0) stats::runif else primarycensored::rexpgrowth
  rprimary_args <- if (growth == 0) list() else list(r = growth)
  return(do.call(primarycensored::rpcens, c(
    list(
      n = n, rdist = sim_dist$rdist, pwindow = 1, swindow = 1, L = 0,
      D = max_delay, rprimary = rprimary, rprimary_args = rprimary_args
    ),
    sim_dist$args
  )))
}

#' A delay's random generator and native parameters from its mean and sd
#' @param family Delay family.
#' @param mean,sd Mean and standard deviation.
#' @return A list with `rdist`, a random generator, and `args`, its
#'   parameters.
#' @keywords internal
.cd_sim_dist <- function(family, mean, sd) {
  return(switch(family,
    lognormal = {
      s <- sqrt(log(1 + (sd / mean)^2))
      list(
        rdist = stats::rlnorm,
        args = list(meanlog = log(mean) - s^2 / 2, sdlog = s)
      )
    },
    gamma = list(
      rdist = stats::rgamma,
      args = list(shape = (mean / sd)^2, rate = mean / sd^2)
    ),
    exponential = list(rdist = stats::rexp, args = list(rate = 1 / mean)),
    weibull = {
      cv <- sd / mean
      shape <- stats::uniroot(function(k) {
        return(sqrt(gamma(1 + 2 / k) / gamma(1 + 1 / k)^2 - 1) - cv)
      }, c(0.1, 50))$root
      list(
        rdist = stats::rweibull,
        args = list(shape = shape, scale = mean / gamma(1 + 1 / shape))
      )
    },
    cli::cli_abort(
      "{.fn simulate_chronodist} does not simulate {.val {family}} delays."
    )
  ))
}
