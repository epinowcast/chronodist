#' Plot the posterior delay distributions
#'
#' Plots each delay's continuous density, before daily censoring, in one
#' panel per delay and pathway. Each panel is drawn by `epidist`'s
#' `autoplot()` method for delay draws (`type = "delay"`), so it has the
#' same style and arguments as other `epidist` models.
#'
#' @param draws Output of [chronodist_delay_draws()].
#' @param true_values Optional data frame with columns `delay`, `mean` and
#'   `sd`, such as the values used to simulate the data. The true density is
#'   drawn as a dashed line in every panel, in the family of the fitted
#'   delay.
#' @param by Optional columns of `draws` to colour by. Defaults to `.row`
#'   when `draws` has more than one row of `newdata`.
#' @param ndraws Number of draws to show as lines. `NULL`, the default,
#'   shows the median and a credible interval instead.
#' @param probs Lower and upper quantiles of the credible interval.
#' @param max_delay Largest delay to show. Defaults to the posterior median
#'   of each delay's 99th percentile.
#' @return A `ggplot` object.
#' @family plot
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
#' plot_chronodist_delays(chronodist_delay_draws(fit))
#' }
#' @export
plot_chronodist_delays <- function(draws, true_values = NULL, by = NULL,
                                   ndraws = NULL, probs = c(0.05, 0.95),
                                   max_delay = NULL) {
  .cd_check_ggplot2()
  checkmate::assert_data_frame(draws)
  checkmate::assert_names(
    names(draws),
    must.include = c(".draw", "delay", "family", "mu")
  )
  if (!is.null(true_values)) {
    checkmate::assert_data_frame(true_values)
    checkmate::assert_names(
      names(true_values),
      must.include = c("delay", "mean", "sd")
    )
  }
  panel <- .cd_delay_label(draws)
  panel <- factor(panel, levels = unique(panel))
  plots <- lapply(levels(panel), function(lab) {
    d <- draws[panel == lab, , drop = FALSE]
    p <- ggplot2::autoplot(
      .cd_as_delay_draws(d),
      type = "delay", by = by, ndraws = ndraws, probs = probs,
      max_delay = max_delay
    )
    p$data$.panel <- factor(lab, levels = levels(panel))
    return(list(plot = p, delay = d$delay[1], family = d$family[1]))
  })
  p <- plots[[1]]$plot
  p$data <- do.call(rbind, lapply(plots, function(x) {
    return(x$plot$data)
  }))
  if (!is.null(true_values)) {
    true_curves <- lapply(plots, function(x) {
      at <- match(x$delay, true_values$delay)
      if (is.na(at)) {
        return(NULL)
      }
      return(.cd_true_density(
        x$family, true_values$mean[at], true_values$sd[at],
        range(x$plot$data$delay), x$plot$data$.panel[1]
      ))
    })
    p <- p + ggplot2::geom_line(
      data = do.call(rbind, true_curves),
      ggplot2::aes(x = .data$delay, y = .data$density),
      linetype = "dashed", colour = "black", linewidth = 0.6,
      inherit.aes = FALSE
    )
  }
  p <- p +
    ggplot2::facet_wrap(ggplot2::vars(.data$.panel), scales = "free") +
    ggplot2::labs(x = "Delay (days)")
  return(p)
}

#' Plot the error and missingness probabilities
#'
#' Shows the posterior median and credible intervals of the probability
#' that a recorded date is wrong and, in a real-time fit, that a date is
#' missing, with [ggdist::stat_pointinterval()].
#'
#' @param draws Output of [chronodist_prob_draws()].
#' @param true_values Optional named numeric vector of true values, such as
#'   `c(perror = 0.05, pmiss = 0.2)`. They are drawn as hollow points.
#' @param .width Widths of the credible intervals, as in `ggdist`.
#' @return A `ggplot` object.
#' @family plot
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
#' plot_chronodist_probs(chronodist_prob_draws(fit))
#' }
#' @export
plot_chronodist_probs <- function(draws, true_values = NULL,
                                  .width = c(0.5, 0.9)) {
  .cd_check_ggplot2()
  if (!requireNamespace("ggdist", quietly = TRUE)) {
    cli::cli_abort(c(
      "The {.pkg ggdist} package is needed to plot probabilities.",
      i = "Install it with {.code install.packages(\"ggdist\")}."
    ))
  }
  checkmate::assert_data_frame(draws)
  checkmate::assert_numeric(.width, lower = 0, upper = 1, min.len = 1)
  checkmate::assert_numeric(true_values, names = "unique", null.ok = TRUE)
  cols <- grep("^(perror|pmiss[a-z]*)$", names(draws), value = TRUE)
  if (length(cols) == 0) {
    cli::cli_abort(c(
      "{.arg draws} has no error or missingness probabilities.",
      i = "Use the output of {.fn chronodist_prob_draws}."
    ))
  }
  row_id <- if (".row" %in% names(draws)) draws$.row else 1L
  long <- data.frame(
    .row = factor(rep(row_id, length(cols))),
    .variable = rep(.cd_prob_label(cols), each = nrow(draws)),
    .value = unlist(draws[cols], use.names = FALSE),
    stringsAsFactors = FALSE
  )
  long$.variable <- factor(
    long$.variable,
    levels = rev(.cd_prob_label(cols))
  )
  one_row <- nlevels(long$.row) == 1
  p <- ggplot2::ggplot(
    long, ggplot2::aes(x = .data$.value, y = .data$.variable)
  )
  if (one_row) {
    p <- p + ggdist::stat_pointinterval(
      .width = .width, colour = .cd_palette()[5]
    )
  } else {
    p <- p +
      ggdist::stat_pointinterval(
        ggplot2::aes(colour = .data$.row),
        .width = .width, position = ggplot2::position_dodge(width = 0.5)
      ) +
      .cd_colour_scale(nlevels(long$.row)) +
      ggplot2::labs(colour = "Row")
  }
  if (!is.null(true_values)) {
    tr <- data.frame(
      .variable = factor(
        .cd_prob_label(names(true_values)),
        levels = levels(long$.variable)
      ),
      .value = unname(true_values)
    )
    p <- p + ggplot2::geom_point(
      data = tr, shape = 21, fill = "white", colour = "black", size = 3,
      stroke = 1
    )
  }
  p <- p +
    ggplot2::labs(x = "Probability", y = NULL) +
    .cd_plot_theme()
  return(p)
}

#' Plot corrected dates against recorded dates
#'
#' A timeline of the corrected line list, with one row per individual and
#' points coloured by event. Recorded dates kept as they are are filled
#' circles. A likely error is a grey cross at its recorded date with an
#' arrow to its estimate. Imputed dates are triangles. Estimates have thin
#' 95% intervals. Events that have probably not happened yet are open
#' triangles at the observation time, when it is given.
#'
#' @param dates Output of [chronodist_dates()].
#' @param ids Individuals to show. Defaults to those with a likely error.
#' @param n Maximum number of individuals to show.
#' @param obs_time Optional observation time, drawn as a dashed line.
#' @return A `ggplot` object.
#' @family plot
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
#' plot_chronodist_dates(chronodist_dates(fit, data))
#' }
#' @export
plot_chronodist_dates <- function(dates, ids = NULL, n = 30,
                                  obs_time = NULL) {
  .cd_check_ggplot2()
  checkmate::assert_data_frame(dates)
  checkmate::assert_names(
    names(dates),
    must.include = c(
      "id", "event", "recorded", "estimate", "lower", "upper", "status"
    )
  )
  checkmate::assert_count(n, positive = TRUE)
  dates$kind <- .cd_plot_status(dates$status)
  if (is.null(ids)) {
    ids <- unique(dates$id[dates$kind == "Likely error"])
    if (length(ids) == 0) {
      cli::cli_inform("No likely errors, so showing every individual.")
      ids <- unique(dates$id)
    }
  }
  ids <- utils::head(unique(ids), n)
  d <- dates[dates$id %in% ids, , drop = FALSE]
  d$event <- factor(d$event, levels = unique(dates$event))
  d$shown <- d$estimate
  d$shown[d$kind == "Recorded"] <- d$recorded[d$kind == "Recorded"]
  late <- d$kind == "Not yet happened"
  d$shown[late] <- if (is.null(obs_time)) NA else as.Date(obs_time)
  first <- tapply(as.numeric(d$shown), d$id, min, na.rm = TRUE)
  d$id <- factor(d$id, levels = names(sort(first, decreasing = TRUE)))
  d$kind <- factor(d$kind, levels = names(.cd_status_shapes()))
  est <- d[d$kind %in% c("Likely error", "Imputed"), , drop = FALSE]
  wrong <- est[!is.na(est$recorded), , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(y = .data$id, colour = .data$event)) +
    ggplot2::geom_linerange(
      data = est, ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
      linewidth = 0.3, na.rm = TRUE
    ) +
    ggplot2::geom_segment(
      data = wrong, ggplot2::aes(x = .data$recorded, xend = .data$estimate),
      colour = "grey50", linewidth = 0.3,
      arrow = ggplot2::arrow(length = ggplot2::unit(0.12, "cm"))
    ) +
    ggplot2::geom_point(
      data = wrong, ggplot2::aes(x = .data$recorded),
      colour = "grey50", shape = 4, size = 1.5
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = .data$shown, shape = .data$kind),
      size = 2, na.rm = TRUE
    ) +
    ggplot2::scale_shape_manual(values = .cd_status_shapes(), drop = TRUE) +
    .cd_colour_scale(nlevels(d$event))
  if (!is.null(obs_time)) {
    p <- p + ggplot2::geom_vline(
      xintercept = as.Date(obs_time), linetype = "dashed", colour = "grey30"
    )
  }
  p <- p +
    ggplot2::labs(
      x = "Date", y = "Individual", colour = "Event", shape = NULL
    ) +
    .cd_plot_theme()
  return(p)
}

#' Collapse date statuses for plotting
#' @param status Statuses from [chronodist_dates()].
#' @return A character vector: `"Recorded"`, `"Likely error"`, `"Imputed"`
#'   or `"Not yet happened"`.
#' @keywords internal
.cd_plot_status <- function(status) {
  out <- rep("Recorded", length(status))
  out[status %in% c("Likely error", "Highly likely error")] <- "Likely error"
  out[status == "Imputed missing"] <- "Imputed"
  out[status == "Not yet happened"] <- "Not yet happened"
  return(out)
}

#' Point shapes for each plotted status
#' @return A named integer vector.
#' @keywords internal
.cd_status_shapes <- function() {
  return(c(
    Recorded = 16L, "Likely error" = 18L, Imputed = 17L,
    "Not yet happened" = 2L
  ))
}

#' Delay draws of one delay as `epidist` delay draws
#'
#' Uses [epidist::add_summaries()], which records the family. An
#' exponential delay becomes a gamma with shape one, which `epidist` has a
#' closed form for.
#' @param d Draws of one delay.
#' @return An `epidist_delay_draws` object.
#' @keywords internal
.cd_as_delay_draws <- function(d) {
  fam <- .cd_family(d$family[1])
  absent <- setdiff(fam$dpars, names(d))
  if (length(absent) > 0) {
    cli::cli_abort(
      "{.arg draws} is missing the delay parameter{?s} {.val {absent}}."
    )
  }
  ids <- intersect(c(".row", ".chain", ".iteration", ".draw"), names(d))
  x <- d[c(ids, fam$dpars)]
  if (identical(.cd_family_name(fam), "exponential")) {
    x$shape <- 1
    fam <- brms::brmsfamily("gamma", link = "log")
  }
  return(epidist::add_summaries(x, family = fam))
}

#' Density of a delay from its mean and standard deviation
#' @param family Family name.
#' @param mean,sd Mean and standard deviation.
#' @param limits Range of delays.
#' @param panel Panel the curve belongs to.
#' @return A data frame with `delay`, `density` and `.panel`.
#' @keywords internal
.cd_true_density <- function(family, mean, sd, limits, panel) {
  delay <- seq(limits[1], limits[2], length.out = 101)
  sim <- .cd_sim_dist(family, mean, sd)
  ddist <- .cd_r_family(family)$ddist
  return(data.frame(
    delay = delay, density = do.call(ddist, c(list(delay), sim$args)),
    .panel = panel
  ))
}

#' Panel label of each delay draw
#' @param draws Delay draws.
#' @return A character vector.
#' @keywords internal
.cd_delay_label <- function(draws) {
  if (!"pathway" %in% names(draws)) {
    return(draws$delay)
  }
  return(paste0(draws$delay, " (", draws$pathway, ")"))
}

#' Readable labels of probability parameters
#' @param x Parameter names, `perror`, `pmiss` or `pmiss<event>`.
#' @return A character vector.
#' @keywords internal
.cd_prob_label <- function(x) {
  out <- ifelse(x == "perror", "Error", "Missing")
  by_event <- grepl("^pmiss.", x)
  out[by_event] <- paste0("Missing (", sub("^pmiss", "", x[by_event]), ")")
  return(out)
}

#' Check `ggplot2` is installed
#' @return `NULL`, invisibly.
#' @keywords internal
.cd_check_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort(c(
      "The {.pkg ggplot2} package is needed to plot.",
      i = "Install it with {.code install.packages(\"ggplot2\")}."
    ))
  }
  return(invisible(NULL))
}

# The theme, palette and colour scale below copy `epidist`'s, which are
# internal. See the draft epidist issue linked from #72.

#' Plot theme, as in `epidist`
#' @return A `ggplot2` theme.
#' @keywords internal
.cd_plot_theme <- function() {
  return(ggplot2::theme_minimal() + ggplot2::theme(
    legend.position = "bottom",
    panel.grid.minor = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  ))
}

#' Colour palette, as in `epidist`
#' @return A character vector of colours.
#' @keywords internal
.cd_palette <- function() {
  return(c(
    "#56B4E9", "#009E73", "#E69F00", "#CC79A7", "#0072B2", "#D55E00",
    "#F0E442", "#999999"
  ))
}

#' Colour and fill scale, as in `epidist`
#' @param n Number of groups.
#' @return A `ggplot2` scale.
#' @keywords internal
.cd_colour_scale <- function(n) {
  aesthetics <- c("colour", "fill")
  if (n <= length(.cd_palette())) {
    return(ggplot2::scale_colour_manual(
      values = .cd_palette(), aesthetics = aesthetics
    ))
  }
  return(ggplot2::scale_colour_viridis_d(end = 0.9, aesthetics = aesthetics))
}
