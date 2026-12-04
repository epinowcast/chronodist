#' Specify the delays between events in a line list
#'
#' Describes which events follow which, and in which groups. Each row is a
#' delay from the event `from` to the event `to`. Within a group the delays
#' must form a tree with a single root event (for example onset), so that
#' every other event has exactly one preceding event. This matches the delay
#' maps used by `chronofix`.
#'
#' Each delay gets its own distributional parameters, named after the delay.
#' The first delay uses the plain names (`mu`, `sigma` for a lognormal), so
#' that it is the delay [epidist::epidist()] treats as the main one. Later
#' delays append their `name`, so a lognormal delay named `hd` has `muhd` and
#' `sigmahd`. Each of these takes a `brms` formula.
#'
#' @param from,to Character vectors of event names. They must match columns
#'   of the line list.
#' @param group Optional list (or vector) giving, for each delay, the groups
#'   it applies to. `NULL` means a single group containing every delay.
#' @param family Character vector of delay families, recycled. One of
#'   `"lognormal"`, `"gamma"` or `"weibull"`.
#' @param name Optional names used to suffix each delay's distributional
#'   parameters. Lower case letters only. The first delay's name is ignored.
#'   Defaults to the letters of `paste0(from, to)`.
#' @return A data frame of class `chronodist_delays`.
#' @family delays
#' @export
#' @examples
#' chronodist_delays(
#'   from = c("onset", "onset", "hosp"),
#'   to = c("report", "hosp", "death")
#' )
chronodist_delays <- function(from, to, group = NULL,
                              family = "lognormal", name = NULL) {
  checkmate::assert_character(from, any.missing = FALSE, min.len = 1)
  checkmate::assert_character(to, any.missing = FALSE, len = length(from))
  family <- rep_len(family, length(from))
  checkmate::assert_subset(family, names(.delay_families()))
  if (is.null(name)) {
    name <- gsub("[^a-z]", "", tolower(paste0(from, to)))
  }
  checkmate::assert_character(name, len = length(from), any.missing = FALSE)
  if (any(!grepl("^[a-z]+$", name[-1]))) {
    cli::cli_abort("Delay {.arg name}s must be lower case letters only.")
  }
  name[1] <- ""
  if (anyDuplicated(name)) {
    cli::cli_abort("Delay {.arg name}s must be unique.")
  }
  if (is.null(group)) {
    group <- rep(list("all"), length(from))
  }
  if (!is.list(group)) {
    group <- as.list(group)
  }
  checkmate::assert_list(group, len = length(from))
  group <- lapply(group, as.character)
  delays <- data.frame(
    from = from, to = to, family = family, name = name,
    stringsAsFactors = FALSE
  )
  delays$group <- group
  class(delays) <- c("chronodist_delays", "data.frame")
  .delay_structure(delays)
  delays
}

#' Supported delay families
#'
#' For each family: the `brms` distributional parameters and links, the
#' `primarycensored` distribution id, the Stan expression giving that
#' distribution's native parameters from the `brms` ones, and R functions
#' for the native parameters, the distribution function and the mean and
#' standard deviation.
#' @return A named list.
#' @keywords internal
.delay_families <- function() {
  list(
    lognormal = list(
      dpars = c("mu", "sigma"), links = c("identity", "log"),
      id = 1L, stan = "mu, sigma",
      native = function(mu, s) list(meanlog = mu, sdlog = s),
      pdist = stats::plnorm,
      mean = function(mu, s) exp(mu + s^2 / 2),
      sd = function(mu, s) sqrt((exp(s^2) - 1) * exp(2 * mu + s^2))
    ),
    gamma = list(
      dpars = c("mu", "shape"), links = c("log", "log"),
      id = 2L, stan = "shape, shape / mu",
      native = function(mu, s) list(shape = s, rate = s / mu),
      pdist = stats::pgamma,
      mean = function(mu, s) mu,
      sd = function(mu, s) mu / sqrt(s)
    ),
    weibull = list(
      dpars = c("mu", "shape"), links = c("log", "log"),
      id = 3L, stan = "shape, mu / tgamma(1 + 1 / shape)",
      native = function(mu, s) list(shape = s, scale = mu / gamma(1 + 1 / s)),
      pdist = stats::pweibull,
      mean = function(mu, s) mu,
      sd = function(mu, s) {
        scale <- mu / gamma(1 + 1 / s)
        scale * sqrt(gamma(1 + 2 / s) - gamma(1 + 1 / s)^2)
      }
    )
  )
}

#' Distributional parameter names of each delay
#' @param delays A `chronodist_delays` object.
#' @return A list with, per delay, the location and second parameter names.
#' @keywords internal
.delay_dpars <- function(delays) {
  fams <- .delay_families()
  lapply(seq_len(nrow(delays)), function(k) {
    paste0(fams[[delays$family[k]]]$dpars, delays$name[k])
  })
}

#' Tree structure of each group
#'
#' Checks every group's delays form a tree with one root and returns, per
#' group, the parent event and the delay into each event, the events in
#' topological order (root first) and the depth of the tree.
#' @param delays A `chronodist_delays` object.
#' @return A list with `events`, `groups` and integer matrices `active`,
#'   `parent`, `pdelay` and `order` (groups by events), and `depth`.
#' @keywords internal
.delay_structure <- function(delays) {
  events <- unique(c(delays$from, delays$to))
  groups <- sort(unique(unlist(delays$group)))
  n_e <- length(events)
  n_g <- length(groups)
  active <- parent <- pdelay <- order <- matrix(0L, n_g, n_e)
  depth <- integer(n_g)
  for (g in seq_len(n_g)) {
    in_group <- vapply(delays$group, function(x) groups[g] %in% x, logical(1))
    d <- delays[in_group, , drop = FALSE]
    from <- match(d$from, events)
    to <- match(d$to, events)
    if (anyDuplicated(to)) {
      cli::cli_abort(c(
        "Delays in group {.val {groups[g]}} do not form a tree.",
        x = "{.val {events[to[duplicated(to)]]}} has more than one parent."
      ))
    }
    nodes <- unique(c(from, to))
    root <- setdiff(nodes, to)
    if (length(root) != 1) {
      cli::cli_abort(
        "Delays in group {.val {groups[g]}} must have exactly one root event."
      )
    }
    active[g, nodes] <- 1L
    parent[g, to] <- from
    pdelay[g, to] <- which(in_group)
    ord <- root
    level <- 0L
    frontier <- root
    while (length(frontier) > 0) {
      frontier <- to[from %in% frontier]
      if (length(frontier) > 0) level <- level + 1L
      ord <- c(ord, frontier)
    }
    if (length(ord) != length(nodes)) {
      cli::cli_abort("Delays in group {.val {groups[g]}} contain a cycle.")
    }
    order[g, seq_along(ord)] <- as.integer(ord)
    depth[g] <- max(level, 1L)
  }
  list(
    events = events, groups = groups, active = active, parent = parent,
    pdelay = pdelay, order = order, depth = depth
  )
}
