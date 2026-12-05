#' Specify the delays between events in a line list
#'
#' Describes which events follow which. Each row is a delay from the event
#' `from` to the event `to`, with its own distribution family and parameters.
#' Within a pathway the delays must form a tree with a single root event (for
#' example onset), so that every other event has exactly one preceding event.
#'
#' Pathways only say which events can happen to an individual. Individuals
#' who are never hospitalised, for example, have no hospitalisation event and
#' their outcome follows onset directly. A delay that applies to several
#' pathways has one set of parameters. Differences between pathways, or any
#' other covariate, go in the `brms` formula of the delay's parameters, e.g.
#' `muhd ~ pathway`. This replaces the separate per-group delays of
#' `chronofix`.
#'
#' Each delay gets its own distributional parameters, named after the delay.
#' The first delay uses the plain names (`mu`, `sigma` for a lognormal), so
#' it is the delay [epidist::epidist()] treats as the main one. Later delays
#' append their `name`, so a lognormal delay named `hd` has `muhd` and
#' `sigmahd`.
#'
#' @param from,to Character vectors of event names. They must match columns
#'   of the line list.
#' @param pathway Optional list (or vector) giving, for each delay, the
#'   pathways it applies to. `NULL` means a single pathway with every delay.
#' @param family A delay family, or a list with one per delay. Any family
#'   [epidist::epidist()] supports and `primarycensored` implements:
#'   [brms::lognormal()] (the default), `Gamma(link = "log")`,
#'   [brms::weibull()], [brms::exponential()] or [epidist::gengamma()].
#'   Character names (`"lognormal"`, `"gamma"`, ...) are also accepted.
#' @param name Optional names used to suffix each delay's distributional
#'   parameters. Lower case letters only. The first delay's name is ignored.
#'   Defaults to the letters of `paste0(from, to)`.
#' @return A data frame of class `chronodist_delays`.
#' @family delays
#' @export
#' @examples
#' chronodist_delays(
#'   from = c("onset", "onset", "hosp"),
#'   to = c("report", "hosp", "death"),
#'   family = list(brms::lognormal(), brms::lognormal(), brms::weibull())
#' )
chronodist_delays <- function(from, to, pathway = NULL,
                              family = brms::lognormal(), name = NULL) {
  checkmate::assert_character(from, any.missing = FALSE, min.len = 1)
  checkmate::assert_character(to, any.missing = FALSE, len = length(from))
  if (is.character(family)) {
    family <- as.list(family)
  } else if (!is.list(family) || inherits(family, "family")) {
    family <- list(family)
  }
  family <- rep_len(family, length(from))
  family <- lapply(family, .cd_family)
  if (is.null(name)) {
    name <- gsub("[^a-z]", "", tolower(paste0(from, to)))
  }
  checkmate::assert_character(name, len = length(from), any.missing = FALSE)
  if (!all(grepl("^[a-z]+$", name[-1]))) {
    cli::cli_abort("Delay {.arg name}s must be lower case letters only.")
  }
  name[1] <- ""
  if (anyDuplicated(name)) {
    cli::cli_abort("Delay {.arg name}s must be unique.")
  }
  if (is.null(pathway)) {
    pathway <- rep(list("all"), length(from))
  }
  if (!is.list(pathway)) {
    pathway <- as.list(pathway)
  }
  checkmate::assert_list(pathway, len = length(from))
  delays <- data.frame(
    from = from, to = to,
    dist = vapply(family, .cd_family_name, character(1)),
    name = name, stringsAsFactors = FALSE
  )
  delays$pathway <- lapply(pathway, as.character)
  delays$family <- family
  class(delays) <- c("chronodist_delays", "data.frame")
  .delay_structure(delays)
  return(delays)
}

#' Convert a `chronofix` delay map to `chronodist` delays
#'
#' `chronofix` gives each group its own copy of a delay. Here a delay that
#' runs between the same events with the same family is shared across the
#' pathways it applies to, and pathway differences can be put in its formula
#' (for example `mu ~ pathway`).
#'
#' @param delay_map A `chronofix` delay map with columns `from`, `to`,
#'   `distribution` (`"gamma"` or `"log-normal"`) and optionally `group`.
#' @return A [chronodist_delays()] object.
#' @family delays
#' @export
#' @examples
#' delay_map <- data.frame(
#'   from = c("onset", "onset", "onset", "hosp"),
#'   to = c("report", "report", "hosp", "death"),
#'   group = c("community", "hospital", "hospital", "hospital"),
#'   distribution = "gamma"
#' )
#' as_chronodist_delays(delay_map)
as_chronodist_delays <- function(delay_map) {
  checkmate::assert_data_frame(delay_map)
  checkmate::assert_names(
    names(delay_map),
    must.include = c("from", "to", "distribution")
  )
  dist_name <- ifelse(delay_map$distribution == "log-normal", "lognormal",
    delay_map$distribution
  )
  group <- if ("group" %in% names(delay_map)) {
    lapply(delay_map$group, as.character)
  } else {
    rep(list("all"), nrow(delay_map))
  }
  key <- paste(delay_map$from, delay_map$to, dist_name)
  keys <- unique(key)
  idx <- match(keys, key)
  return(chronodist_delays(
    from = delay_map$from[idx], to = delay_map$to[idx],
    pathway = lapply(keys, function(k) {
      return(unique(unlist(group[key == k])))
    }),
    family = as.list(dist_name[idx])
  ))
}

#' Resolve a delay family through `epidist`
#'
#' Uses [epidist::epidist_family()] to give the family its `epidist`
#' distributional parameters, links and Stan parameterisation.
#' @param family A family object, family function or name.
#' @return An `epidist` family.
#' @keywords internal
.cd_family <- function(family) {
  if (is.character(family)) {
    family <- switch(family,
      lognormal = brms::lognormal(),
      gamma = brms::brmsfamily("gamma", link = "log"),
      weibull = brms::weibull(),
      exponential = brms::exponential(),
      gengamma = epidist::gengamma(),
      cli::cli_abort("Unknown delay family {.val {family}}.")
    )
  }
  if (!is.null(family$param)) {
    return(family)
  }
  stub <- structure(list(), class = "chronodist_family_stub")
  fam <- epidist::epidist_family(stub, family)
  name <- .cd_family_name(fam)
  id <- tryCatch(
    primarycensored::pcd_stan_dist_id(name),
    error = function(e) {
      return(NA)
    }
  )
  if (is.na(id)) {
    cli::cli_abort(
      "{.val {name}} is not a delay family {.pkg primarycensored} supports."
    )
  }
  fam$pcd_id <- id
  return(fam)
}

#' @method assert_epidist chronodist_family_stub
#' @export
assert_epidist.chronodist_family_stub <- function(data, ...) {
  return(invisible(NULL))
}

#' Name of a delay family
#' @param family A family object.
#' @return The family name, or the custom family's name.
#' @keywords internal
.cd_family_name <- function(family) {
  if (identical(family$family, "custom")) {
    return(family$name)
  }
  return(family$family)
}

#' Distributional parameter names of each delay
#' @param delays A `chronodist_delays` object.
#' @return A list with, per delay, its parameter names in family order.
#' @keywords internal
.delay_dpars <- function(delays) {
  return(lapply(seq_len(nrow(delays)), function(k) {
    return(paste0(delays$family[[k]]$dpars, delays$name[k]))
  }))
}

#' Default priors of each delay, from `epidist`
#'
#' Takes [epidist::epidist_family_prior()] for each delay's family and
#' renames its parameters to the delay's. Parameters it gives no prior get
#' weakly informative defaults.
#' @param delays A `chronodist_delays` object.
#' @return A `brmsprior`.
#' @keywords internal
.delay_priors <- function(delays) {
  out <- list()
  dpars <- .delay_dpars(delays)
  for (k in seq_len(nrow(delays))) {
    fam <- delays$family[[k]]
    p <- epidist::epidist_family_prior(fam, brms::bf(mu ~ 1))
    base <- fam$dpars
    have <- if (is.null(p)) {
      character(0)
    } else {
      ifelse(nzchar(p$dpar), p$dpar, "mu")
    }
    extra <- lapply(setdiff(base, have), function(dp) {
      return(brms::prior_string(
        if (dp == "mu") "normal(1.5, 1)" else "normal(0, 1)",
        class = "Intercept", dpar = if (dp == "mu") "" else dp
      ))
    })
    p <- Reduce(`+`, c(if (!is.null(p)) list(p), extra))
    dp <- ifelse(nzchar(p$dpar), p$dpar, "mu")
    renamed <- dpars[[k]][match(dp, base)]
    p$dpar <- ifelse(renamed == "mu", "", renamed)
    out[[k]] <- p
  }
  return(Reduce(`+`, out))
}

#' R functions for a delay family
#'
#' Maps a family's `brms` parameters to the native parameters of its R
#' distribution function, for post-processing.
#' @param name Family name.
#' @return A list with `pdist`, `ddist`, `native` (a function of the
#'   parameters in family order), `mean` and `sd`.
#' @keywords internal
.cd_r_family <- function(name) {
  return(switch(name,
    lognormal = list(
      pdist = stats::plnorm,
      ddist = stats::dlnorm,
      native = function(mu, sigma) {
        return(list(meanlog = mu, sdlog = sigma))
      },
      mean = function(mu, sigma) {
        return(exp(mu + sigma^2 / 2))
      },
      sd = function(mu, sigma) {
        return(sqrt((exp(sigma^2) - 1) * exp(2 * mu + sigma^2)))
      }
    ),
    gamma = list(
      pdist = stats::pgamma,
      ddist = stats::dgamma,
      native = function(mu, shape) {
        return(list(shape = shape, rate = shape / mu))
      },
      mean = function(mu, shape) {
        return(mu)
      },
      sd = function(mu, shape) {
        return(mu / sqrt(shape))
      }
    ),
    weibull = list(
      pdist = stats::pweibull,
      ddist = stats::dweibull,
      native = function(mu, shape) {
        return(list(shape = shape, scale = mu / gamma(1 + 1 / shape)))
      },
      mean = function(mu, shape) {
        return(mu)
      },
      sd = function(mu, shape) {
        return(mu / gamma(1 + 1 / shape) *
          sqrt(gamma(1 + 2 / shape) - gamma(1 + 1 / shape)^2))
      }
    ),
    exponential = list(
      pdist = stats::pexp,
      ddist = stats::dexp,
      native = function(mu) {
        return(list(rate = 1 / mu))
      },
      mean = function(mu) {
        return(mu)
      },
      sd = function(mu) {
        return(mu)
      }
    ),
    gengamma = {
      if (!requireNamespace("flexsurv", quietly = TRUE)) {
        cli::cli_abort(
          "The {.pkg flexsurv} package is needed for gengamma delays."
        )
      }
      list(
        pdist = flexsurv::pgengamma.orig,
        ddist = flexsurv::dgengamma.orig,
        native = .gengamma_stacy,
        mean = function(mu, sigma, Q) {
          p <- .gengamma_stacy(mu, sigma, Q)
          return(p$scale * .gengamma_moment(p, 1))
        },
        sd = function(mu, sigma, Q) {
          p <- .gengamma_stacy(mu, sigma, Q)
          g1 <- .gengamma_moment(p, 1)
          return(p$scale * sqrt(.gengamma_moment(p, 2) - g1^2))
        }
      )
    },
    cli::cli_abort(c(
      "Post-processing is not yet available for {.val {name}} delays.",
      i = "Fitting works; summarise the posterior draws directly."
    ))
  ))
}

#' Generalised gamma parameters in the Stacy form
#'
#' [epidist::gengamma()] uses the Prentice form of `flexsurv::dgengamma()`.
#' `primarycensored` and `flexsurv::pgengamma.orig()` use the Stacy form,
#' which needs `Q > 0`.
#' @param mu,sigma,Q Prentice parameters.
#' @return A list with `shape`, `scale` and `k`.
#' @keywords internal
.gengamma_stacy <- function(mu, sigma, Q) {
  return(list(
    shape = Q / sigma,
    scale = exp(mu + 2 * sigma * log(Q) / Q),
    k = 1 / Q^2
  ))
}

#' Scaled raw moment of the Stacy generalised gamma
#' @param p Stacy parameters from [.gengamma_stacy()].
#' @param r Order of the moment.
#' @return `E[T^r] / scale^r`.
#' @keywords internal
.gengamma_moment <- function(p, r) {
  return(exp(lgamma(p$k + r / p$shape) - lgamma(p$k)))
}

#' Tree structure of each pathway
#'
#' Checks every pathway's delays form a tree with one root and returns, per
#' pathway, the parent event and the delay into each event, the events in
#' topological order (root first) and the depth of the tree.
#' @param delays A `chronodist_delays` object.
#' @return A list with `events`, `pathways` and integer matrices `active`,
#'   `parent`, `pdelay` and `order` (pathways by events), and `depth`.
#' @keywords internal
.delay_structure <- function(delays) {
  events <- unique(c(delays$from, delays$to))
  pathways <- sort(unique(unlist(delays$pathway)))
  n_e <- length(events)
  n_g <- length(pathways)
  active <- parent <- pdelay <- topo <- matrix(0L, n_g, n_e)
  depth <- integer(n_g)
  for (g in seq_len(n_g)) {
    in_g <- vapply(
      delays$pathway, function(x) {
        return(pathways[g] %in% x)
      }, logical(1)
    )
    d <- delays[in_g, , drop = FALSE]
    from <- match(d$from, events)
    to <- match(d$to, events)
    if (anyDuplicated(to)) {
      cli::cli_abort(c(
        "Delays in pathway {.val {pathways[g]}} do not form a tree.",
        x = "{.val {events[to[duplicated(to)]]}} has more than one parent."
      ))
    }
    nodes <- unique(c(from, to))
    root <- setdiff(nodes, to)
    if (length(root) != 1) {
      cli::cli_abort(
        "Delays in pathway {.val {pathways[g]}} must have exactly one root."
      )
    }
    active[g, nodes] <- 1L
    parent[g, to] <- from
    pdelay[g, to] <- which(in_g)
    ord <- root
    level <- 0L
    frontier <- root
    while (length(frontier) > 0) {
      frontier <- to[from %in% frontier]
      if (length(frontier) > 0) level <- level + 1L
      ord <- c(ord, frontier)
    }
    if (length(ord) != length(nodes)) {
      cli::cli_abort("Delays in pathway {.val {pathways[g]}} contain a cycle.")
    }
    topo[g, seq_along(ord)] <- as.integer(ord)
    depth[g] <- max(level, 1L)
  }
  return(list(
    events = events, pathways = pathways, active = active, parent = parent,
    pdelay = pdelay, order = topo, depth = depth
  ))
}
