#' Plot posterior delay draws
#'
#' `plot()` and `autoplot()` methods for the draws from
#' [chronodist_delay_draws()]. Each delay and pathway gets its own panel,
#' drawn by `epidist`'s
#' [plot()][epidist::plot.epidist_delay_draws] method for delay draws in the
#' delay's family, so the plots have the same style and arguments as other
#' `epidist` models.
#'
#' `type = "parameters"`, the default, draws the posterior density of each
#' delay's distributional parameters, mean and standard deviation.
#' `type = "delay"` draws each delay's continuous density, before daily
#' censoring.
#'
#' @param x,object Output of [chronodist_delay_draws()].
#' @param type `"parameters"` or `"delay"`, as in `epidist`.
#' @param true_values Optional data frame with columns `delay`, `mean` and
#'   `sd`, such as the values used to simulate the data. They are drawn as
#'   dashed lines in the panels of the delays they give.
#' @param by Optional columns of the draws to colour by. Defaults to `.row`
#'   when the draws have more than one row of `newdata`.
#' @param ... Passed to `epidist`'s method, for example `ndraws`, `probs`
#'   and `max_delay`.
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
#' draws <- chronodist_delay_draws(fit)
#' plot(draws)
#' plot(draws, type = "delay")
#' }
#' @method plot chronodist_delay_draws
#' @export
plot.chronodist_delay_draws <- function(x, ...) {
  .cd_check_ggplot2()
  return(ggplot2::autoplot(x, ...))
}

#' @rdname plot.chronodist_delay_draws
#' @exportS3Method ggplot2::autoplot
autoplot.chronodist_delay_draws <- function(object,
                                            type = c("parameters", "delay"),
                                            true_values = NULL, by = NULL,
                                            ...) {
  .cd_check_ggplot2()
  type <- match.arg(type)
  checkmate::assert_data_frame(object)
  checkmate::assert_names(
    names(object),
    must.include = c(".draw", "delay", "family", "mu")
  )
  if (!is.null(true_values)) {
    checkmate::assert_data_frame(true_values)
    checkmate::assert_names(
      names(true_values),
      must.include = c("delay", "mean", "sd")
    )
  }
  draws <- as.data.frame(object)
  label <- .cd_delay_label(draws)
  facet <- factor(label, levels = unique(label))
  panels <- lapply(levels(facet), function(lab) {
    d <- draws[facet == lab, , drop = FALSE]
    pars <- NULL
    if (type == "parameters" && d$family[1] == "exponential") {
      pars <- c("mu", "mean", "sd")
    }
    p <- ggplot2::autoplot(
      .cd_as_delay_draws(d, by),
      type = type, by = by, pars = pars, ...
    )
    p$data$.facet <- factor(lab, levels = levels(facet))
    truth <- .cd_panel_truth(true_values, d$delay[1], d$family[1], type, p)
    return(list(plot = p, truth = truth))
  })
  p <- panels[[1]]$plot
  p$data <- do.call(rbind, lapply(panels, function(x) {
    return(x$plot$data)
  }))
  truth <- do.call(rbind, lapply(panels, function(x) {
    return(x$truth)
  }))
  if (identical(type, "parameters")) {
    if (!is.null(truth)) {
      p <- p + ggplot2::geom_vline(
        data = truth, ggplot2::aes(xintercept = .data$value),
        linetype = "dashed", colour = "grey30"
      )
    }
    return(p + ggplot2::facet_wrap(
      ggplot2::vars(.data$.facet, .data$parameter),
      scales = "free"
    ))
  }
  if (!is.null(truth)) {
    p <- p + ggplot2::geom_line(
      data = truth, ggplot2::aes(x = .data$delay, y = .data$density),
      linetype = "dashed", colour = "grey30", inherit.aes = FALSE
    )
  }
  return(
    p +
      ggplot2::facet_wrap(ggplot2::vars(.data$.facet), scales = "free") +
      ggplot2::labs(x = "Delay (days)")
  )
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

#' Mark draws as `chronodist` delay draws
#' @param x A data frame of delay draws.
#' @return `x` with the `chronodist_delay_draws` class, which gives it
#'   [plot()][plot.chronodist_delay_draws] and `autoplot()` methods.
#' @keywords internal
.cd_new_delay_draws <- function(x) {
  class(x) <- unique(c("chronodist_delay_draws", class(x)))
  return(x)
}

#' Delay draws of one delay as `epidist` delay draws
#'
#' Uses [epidist::add_summaries()], which records the family. An
#' exponential delay becomes a gamma with shape one, which `epidist` has a
#' closed form for.
#' @param d Draws of one delay.
#' @param by Columns to keep for colouring, or `NULL`.
#' @return An `epidist_delay_draws` object.
#' @keywords internal
.cd_as_delay_draws <- function(d, by = NULL) {
  fam <- .cd_family(d$family[1])
  absent <- setdiff(fam$dpars, names(d))
  if (length(absent) > 0) {
    cli::cli_abort(
      "{.arg draws} is missing the delay parameter{?s} {.val {absent}}."
    )
  }
  ids <- intersect(c(".row", ".chain", ".iteration", ".draw", by), names(d))
  x <- d[c(ids, fam$dpars)]
  if (identical(.cd_family_name(fam), "exponential")) {
    x$shape <- 1
    fam <- brms::brmsfamily("gamma", link = "log")
  }
  return(epidist::add_summaries(x, family = fam))
}

#' True values of one delay's panel, as plotted
#'
#' For `type = "parameters"` these are the plotted parameters' true values,
#' and for `type = "delay"` the true density over the panel's delays.
#' @inheritParams .cd_delay_truth
#' @param type Plot type.
#' @param p The panel's plot from `epidist`.
#' @return A data frame, or `NULL`. It warns when a delay has true values
#'   that cannot be drawn.
#' @keywords internal
.cd_panel_truth <- function(true_values, delay, family, type, p) {
  truth <- .cd_delay_truth(true_values, delay, family)
  if (is.null(truth)) {
    return(NULL)
  }
  facet <- p$data$.facet[1]
  if (identical(type, "parameters")) {
    truth <- truth[names(truth) %in% p$data$parameter]
    if (length(truth) == 0) {
      return(NULL)
    }
    return(data.frame(
      .facet = facet, parameter = names(truth), value = unname(truth)
    ))
  }
  dpars <- .cd_family(family)$dpars
  if (!all(dpars %in% names(truth))) {
    cli::cli_warn(
      "Cannot draw the true {.val {family}} delay {.val {delay}} from its
       mean and standard deviation, so it has no true line."
    )
    return(NULL)
  }
  r_fam <- .cd_r_family(family)
  x <- sort(unique(p$data$delay))
  native <- do.call(r_fam$native, as.list(truth[dpars]))
  return(data.frame(
    .facet = facet, delay = x,
    density = do.call(r_fam$ddist, c(list(x), native))
  ))
}

#' True values of one delay
#'
#' Gives the delay's mean and standard deviation and, for the families
#' [simulate_chronodist()] simulates, its distributional parameters in
#' `brms` names.
#' @param true_values `NULL` or a data frame with columns `delay`, `mean`
#'   and `sd`.
#' @param delay Name of the delay.
#' @param family Family name.
#' @return A named numeric vector, or `NULL` when `true_values` does not
#'   give the delay.
#' @keywords internal
.cd_delay_truth <- function(true_values, delay, family) {
  if (is.null(true_values)) {
    return(NULL)
  }
  at <- match(delay, true_values$delay)
  if (is.na(at)) {
    return(NULL)
  }
  m <- true_values$mean[at]
  s <- true_values$sd[at]
  dpars <- switch(family,
    lognormal = {
      native <- .cd_sim_dist(family, m, s)$args
      c(mu = native$meanlog, sigma = native$sdlog)
    },
    gamma = c(mu = m, shape = (m / s)^2),
    exponential = c(mu = m),
    weibull = c(mu = m, shape = .cd_sim_dist(family, m, s)$args$shape),
    NULL
  )
  return(c(dpars, mean = m, sd = s))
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

# The theme, palette and colour scale come from epidist when it exports
# them (epinowcast/epidist#826). Until then they are copies of epidist's.

#' An `epidist` plot style function, if `epidist` exports it
#' @param name Function name.
#' @return The function, or `NULL`.
#' @keywords internal
.cd_epidist_style <- function(name) {
  if (name %in% getNamespaceExports("epidist")) {
    return(getExportedValue("epidist", name))
  }
  return(NULL)
}

#' Plot theme, from `epidist`
#' @return A `ggplot2` theme.
#' @keywords internal
.cd_plot_theme <- function() {
  ep_theme <- .cd_epidist_style("theme_epidist")
  if (!is.null(ep_theme)) {
    return(ep_theme())
  }
  return(ggplot2::theme_minimal() + ggplot2::theme(
    legend.position = "bottom",
    panel.grid.minor = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  ))
}

#' Colour palette, from `epidist`
#' @return A character vector of colours.
#' @keywords internal
.cd_palette <- function() {
  ep_palette <- .cd_epidist_style("epidist_palette")
  if (!is.null(ep_palette)) {
    return(ep_palette())
  }
  return(c(
    "#56B4E9", "#009E73", "#E69F00", "#CC79A7", "#0072B2", "#D55E00",
    "#F0E442", "#999999"
  ))
}

#' Colour and fill scale, from `epidist`
#' @param n Number of groups.
#' @return A `ggplot2` scale.
#' @keywords internal
.cd_colour_scale <- function(n) {
  ep_scale <- .cd_epidist_style("scale_colour_epidist")
  if (!is.null(ep_scale)) {
    return(ep_scale())
  }
  aesthetics <- c("colour", "fill")
  if (n <= length(.cd_palette())) {
    return(ggplot2::scale_colour_manual(
      values = .cd_palette(), aesthetics = aesthetics
    ))
  }
  return(ggplot2::scale_colour_viridis_d(end = 0.9, aesthetics = aesthetics))
}
