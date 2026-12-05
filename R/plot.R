#' Plot the posterior delay distributions
#'
#' Draws the density of each delay for a set of posterior draws, with its
#' median and a credible interval, in one panel per delay and pathway. The
#' style follows [epidist::plot_delays()].
#'
#' @param draws Output of [chronodist_delay_draws()].
#' @param truth Optional data frame with columns `delay`, `mean` and `sd`,
#'   such as the values used to simulate the data. The true density is
#'   drawn as a dashed line, in the family of the fitted delay.
#' @param ndraws Maximum number of draws to use.
#' @param probs Lower and upper quantiles of the credible interval.
#' @param max_delay Largest delay to show. Defaults to a little past the
#'   posterior median of each delay's mean plus three standard deviations.
#' @return A `ggplot` object.
#' @family plot
#' @export
plot_chronodist_delays <- function(draws, truth = NULL, ndraws = 100,
                                   probs = c(0.05, 0.95), max_delay = NULL) {
  .cd_check_ggplot2()
  checkmate::assert_data_frame(draws)
  checkmate::assert_names(
    names(draws),
    must.include = c(".draw", "delay", "family", "mu")
  )
  checkmate::assert_count(ndraws, positive = TRUE)
  checkmate::assert_numeric(probs, lower = 0, upper = 1, len = 2)
  checkmate::assert_number(max_delay, lower = 0, null.ok = TRUE)
  if (!is.null(truth)) {
    checkmate::assert_data_frame(truth)
    checkmate::assert_names(
      names(truth),
      must.include = c("delay", "mean", "sd")
    )
  }
  draws$.panel <- .cd_delay_label(draws)
  draws$.panel <- factor(draws$.panel, levels = unique(draws$.panel))
  draws$.group <- if (".row" %in% names(draws)) draws$.row else 1L
  keep <- .cd_thin_draws(draws$.draw, ndraws)
  draws <- draws[draws$.draw %in% keep, , drop = FALSE]
  groups <- split(draws, draws[c(".panel", ".group")], drop = TRUE)
  curves <- list()
  true_curves <- list()
  for (d in groups) {
    delay_grid <- .cd_delay_grid(d, max_delay)
    dens <- .cd_delay_density(d, delay_grid)
    qs <- apply(dens, 2, stats::quantile, c(0.5, probs), names = FALSE)
    curves[[length(curves) + 1]] <- data.frame(
      .panel = d$.panel[1], .group = factor(d$.group[1]), delay = delay_grid,
      density = qs[1, ], lower = qs[2, ], upper = qs[3, ],
      stringsAsFactors = FALSE
    )
    at <- match(d$delay[1], truth$delay)
    if (!is.na(at) && d$.group[1] == draws$.group[1]) {
      sim <- .cd_sim_dist(d$family[1], truth$mean[at], truth$sd[at])
      ddist <- .cd_r_family(d$family[1])$ddist
      true_curves[[length(true_curves) + 1]] <- data.frame(
        .panel = d$.panel[1], delay = delay_grid,
        density = do.call(ddist, c(list(delay_grid), sim$args)),
        stringsAsFactors = FALSE
      )
    }
  }
  curves <- do.call(rbind, curves)
  one_group <- nlevels(curves$.group) == 1
  p <- ggplot2::ggplot(
    curves, ggplot2::aes(x = .data$delay, y = .data$density)
  )
  if (one_group) {
    p <- p +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
        fill = .cd_palette()[1], alpha = 0.4
      ) +
      ggplot2::geom_line(colour = "grey20", linewidth = 0.8)
  } else {
    p <- p +
      ggplot2::geom_ribbon(
        ggplot2::aes(
          ymin = .data$lower, ymax = .data$upper, fill = .data$.group
        ),
        alpha = 0.3
      ) +
      ggplot2::geom_line(
        ggplot2::aes(colour = .data$.group),
        linewidth = 0.8
      ) +
      .cd_colour_scale(nlevels(curves$.group)) +
      ggplot2::labs(colour = "Row", fill = "Row")
  }
  if (length(true_curves) > 0) {
    p <- p + ggplot2::geom_line(
      data = do.call(rbind, true_curves), linetype = "dashed",
      colour = "black", linewidth = 0.6
    )
  }
  p <- p +
    ggplot2::facet_wrap(ggplot2::vars(.data$.panel), scales = "free") +
    ggplot2::labs(x = "Delay (days)", y = "Density") +
    .cd_plot_theme()
  return(p)
}

#' Plot the error and missingness probabilities
#'
#' Shows the posterior median and credible intervals of the probability
#' that a recorded date is wrong and, in a real-time fit, that a date is
#' missing.
#'
#' @param draws Output of [chronodist_prob_draws()].
#' @param truth Optional named numeric vector of true values, such as
#'   `c(perror = 0.05, pmiss = 0.2)`. They are drawn as crosses.
#' @param widths Widths of the inner and outer credible intervals.
#' @return A `ggplot` object.
#' @family plot
#' @export
plot_chronodist_probs <- function(draws, truth = NULL, widths = c(0.5, 0.9)) {
  .cd_check_ggplot2()
  checkmate::assert_data_frame(draws)
  checkmate::assert_numeric(
    widths,
    lower = 0, upper = 1, len = 2, sorted = TRUE
  )
  checkmate::assert_numeric(truth, names = "unique", null.ok = TRUE)
  cols <- grep("^(perror|pmiss[a-z]*)$", names(draws), value = TRUE)
  if (length(cols) == 0) {
    cli::cli_abort(c(
      "{.arg draws} has no error or missingness probabilities.",
      i = "Use the output of {.fn chronodist_prob_draws}."
    ))
  }
  group <- if (".row" %in% names(draws)) draws$.row else 1L
  summ <- list()
  for (col in cols) {
    for (g in unique(group)) {
      x <- draws[[col]][group == g]
      qs <- stats::quantile(
        x, c(0.5, (1 - widths) / 2, (1 + widths) / 2),
        names = FALSE
      )
      summ[[length(summ) + 1]] <- data.frame(
        parameter = .cd_prob_label(col), .group = g, median = qs[1],
        inner_lower = qs[2], outer_lower = qs[3], inner_upper = qs[4],
        outer_upper = qs[5], stringsAsFactors = FALSE
      )
    }
  }
  summ <- do.call(rbind, summ)
  summ$parameter <- factor(summ$parameter, levels = rev(unique(summ$parameter)))
  summ$.group <- factor(summ$.group)
  one_group <- nlevels(summ$.group) == 1
  aes_group <- if (one_group) {
    ggplot2::aes(y = .data$parameter)
  } else {
    ggplot2::aes(y = .data$parameter, colour = .data$.group)
  }
  pos <- ggplot2::position_dodge(width = if (one_group) 0 else 0.5)
  colour <- if (one_group) list(colour = .cd_palette()[5]) else list()
  p <- ggplot2::ggplot(summ, aes_group) +
    do.call(ggplot2::geom_linerange, c(list(
      ggplot2::aes(xmin = .data$outer_lower, xmax = .data$outer_upper),
      linewidth = 0.6, position = pos
    ), colour)) +
    do.call(ggplot2::geom_linerange, c(list(
      ggplot2::aes(xmin = .data$inner_lower, xmax = .data$inner_upper),
      linewidth = 2, position = pos
    ), colour)) +
    do.call(ggplot2::geom_point, c(list(
      ggplot2::aes(x = .data$median),
      size = 2.5, position = pos
    ), colour))
  if (!one_group) {
    p <- p + .cd_colour_scale(nlevels(summ$.group)) +
      ggplot2::labs(colour = "Row")
  }
  if (!is.null(truth)) {
    tr <- data.frame(
      parameter = factor(
        .cd_prob_label(names(truth)),
        levels = levels(summ$parameter)
      ),
      value = unname(truth)
    )
    p <- p + ggplot2::geom_point(
      data = tr, ggplot2::aes(x = .data$value, y = .data$parameter),
      shape = 4, size = 3, stroke = 1.2, colour = "black",
      inherit.aes = FALSE
    )
  }
  p <- p +
    ggplot2::labs(x = "Probability", y = NULL) +
    .cd_plot_theme()
  return(p)
}

#' Plot recorded against estimated dates
#'
#' A timeline of the corrected line list. Each row is an individual. Open
#' circles are recorded dates and filled points the estimated true dates,
#' with their 95% intervals, coloured by event. The shape of an estimate
#' gives its status. Arrows join a recorded date flagged as a possible
#' error to its estimate.
#'
#' @param dates Output of [chronodist_dates()].
#' @param n Number of individuals to show. Individuals with a flagged,
#'   imputed or not yet happened date come first.
#' @param obs_time Optional observation time, drawn as a dashed line.
#' @return A `ggplot` object.
#' @family plot
#' @export
plot_chronodist_dates <- function(dates, n = 30, obs_time = NULL) {
  .cd_check_ggplot2()
  checkmate::assert_data_frame(dates)
  checkmate::assert_names(
    names(dates),
    must.include = c(
      "id", "event", "recorded", "estimate", "lower", "upper", "status"
    )
  )
  checkmate::assert_count(n, positive = TRUE)
  ids <- unique(dates$id)
  flagged <- unique(dates$id[dates$status != "Correct"])
  ids <- c(intersect(ids, flagged), setdiff(ids, flagged))[
    seq_len(min(n, length(ids)))
  ]
  d <- dates[dates$id %in% ids, , drop = FALSE]
  first <- tapply(
    pmin(as.numeric(d$recorded), as.numeric(d$estimate), na.rm = TRUE),
    d$id, min,
    na.rm = TRUE
  )
  d$id <- factor(d$id, levels = names(sort(first, decreasing = TRUE)))
  d$status <- factor(d$status, levels = names(.cd_status_shapes()))
  d$event <- factor(d$event, levels = unique(dates$event))
  errors <- d[grepl("error", d$status, fixed = TRUE) & !is.na(d$recorded) &
    !is.na(d$estimate) & d$recorded != d$estimate, , drop = FALSE]
  recorded <- d[!is.na(d$recorded), , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(y = .data$id, colour = .data$event)) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
      linewidth = 0.8, alpha = 0.4, na.rm = TRUE
    ) +
    ggplot2::geom_segment(
      data = errors,
      ggplot2::aes(x = .data$recorded, xend = .data$estimate),
      colour = "grey40", linewidth = 0.4,
      arrow = ggplot2::arrow(length = ggplot2::unit(0.15, "cm"))
    ) +
    ggplot2::geom_point(
      data = recorded, ggplot2::aes(x = .data$recorded),
      shape = 1, size = 2.5
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = .data$estimate, shape = .data$status),
      size = 1.8, na.rm = TRUE
    ) +
    ggplot2::scale_shape_manual(values = .cd_status_shapes(), drop = TRUE) +
    .cd_colour_scale(length(unique(d$event)))
  if (!is.null(obs_time)) {
    p <- p + ggplot2::geom_vline(
      xintercept = as.Date(obs_time), linetype = "dashed", colour = "grey30"
    )
  }
  p <- p +
    ggplot2::labs(
      x = "Date", y = "Individual", colour = "Event", shape = "Status"
    ) +
    .cd_plot_theme() +
    ggplot2::theme(legend.box = "vertical")
  return(p)
}

#' Point shapes for each date status
#' @return A named integer vector.
#' @keywords internal
.cd_status_shapes <- function() {
  return(c(
    Correct = 16L, "Possible error" = 18L, "Likely error" = 15L,
    "Highly likely error" = 4L, "Imputed missing" = 17L,
    "Not yet happened" = 2L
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

#' Evenly spaced subset of draw numbers
#' @param draw Draw numbers.
#' @param ndraws Maximum number to keep.
#' @return The draw numbers to keep.
#' @keywords internal
.cd_thin_draws <- function(draw, ndraws) {
  u <- sort(unique(draw))
  if (length(u) <= ndraws) {
    return(u)
  }
  return(u[unique(round(seq(1, length(u), length.out = ndraws)))])
}

#' Grid of delays to evaluate a density on
#' @param d Draws of one delay.
#' @param max_delay Optional largest delay.
#' @return A numeric vector.
#' @keywords internal
.cd_delay_grid <- function(d, max_delay = NULL) {
  if (is.null(max_delay)) {
    fam <- .cd_r_family(d$family[1])
    dp <- .cd_draw_dpars(d)
    upper <- do.call(fam$mean, dp) + 3 * do.call(fam$sd, dp)
    max_delay <- 1.1 * stats::median(upper)
  }
  return(seq(0, max_delay, length.out = 200))
}

#' Density of a delay for each draw
#' @param d Draws of one delay.
#' @param delay_grid Delays to evaluate at.
#' @return A matrix with one row per draw and one column per delay.
#' @keywords internal
.cd_delay_density <- function(d, delay_grid) {
  fam <- .cd_r_family(d$family[1])
  native <- do.call(fam$native, .cd_draw_dpars(d))
  dens <- vapply(delay_grid, function(x) {
    return(do.call(fam$ddist, c(list(x), native)))
  }, numeric(nrow(d)))
  return(matrix(dens, nrow = nrow(d)))
}

#' Distributional parameters of delay draws in family order
#' @param d Draws of one delay.
#' @return A list of numeric vectors.
#' @keywords internal
.cd_draw_dpars <- function(d) {
  dpars <- .cd_family(d$family[1])$dpars
  absent <- setdiff(dpars, names(d))
  if (length(absent) > 0) {
    cli::cli_abort(
      "{.arg draws} is missing the delay parameter{?s} {.val {absent}}."
    )
  }
  return(unname(as.list(d[dpars])))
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
