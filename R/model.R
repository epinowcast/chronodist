#' The `chronodist` model as an `epidist` model type
#'
#' `chronodist` registers a model for line lists with several event dates per
#' individual as an [epidist::epidist()] model type. The model follows
#' `chronofix`. True event dates are linked by delays on a tree. A recorded
#' date is wrong with probability `perror`, in which case it is uniform over
#' the possible dates. Dates may be missing. Rather than sampling the true
#' dates and error indicators, the likelihood sums over them on a daily grid,
#' so the model can be fitted by `brms` with Hamiltonian Monte Carlo.
#'
#' The distributional parameters are, for each delay, its location and second
#' parameter (see [chronodist_delays()]), `perror` (logit link), `pmiss`
#' (logit link, real-time fits only, or one `pmiss<event>` per event with
#' `pmiss_by_event = TRUE`), `pgrowth` (identity link, with
#' `primary = "expgrowth"`) and `prob` (logit link, the probability of the
#' first outcome branch with `branches`). Each takes a `brms` formula, for
#' example `brms::bf(mu ~ 1, muhd ~ age, perror ~ site)`.
#'
#' Every delay is discretised to daily dates with the double censored
#' distributions of `primarycensored`, truncated at `max_delay`. Chaining
#' daily distributions through an unrecorded intermediate event ignores the
#' time within that day, which is an approximation.
#'
#' @name chronodist-model
#' @keywords internal
NULL

#' @method epidist_family_model epidist_chronodist_model
#' @importFrom epidist epidist_family_model
#' @export
epidist_family_model.epidist_chronodist_model <- function(data, family, ...) {
  delays <- attr(data, "delays")
  first <- delays$dist[1]
  if (!identical(.cd_family_name(family), first)) {
    cli::cli_abort(c(
      "{.arg family} must match the family of the first delay.",
      i = "Use {.code family = {first}()} in {.fn epidist}."
    ))
  }
  spec <- .cd_dpar_spec(data)
  n_e <- length(attr(data, "structure")$events)
  fam <- brms::custom_family(
    "chronodist",
    dpars = spec$dpars, links = spec$links,
    lb = spec$lb, ub = spec$ub,
    type = "int",
    vars = c(
      paste0("vint", seq_len(6 + n_e)), "vreal1",
      "cd_active", "cd_parent", "cd_pdelay", "cd_order", "cd_depth",
      "cd_srow", "cd_D", "cd_log_nerr", "cd_entry", "cd_bg",
      "primary_params"
    ),
    loop = FALSE,
    log_lik = .cd_log_lik,
    posterior_predict = .cd_posterior_predict
  )
  attrs <- attributes(data)
  fam$chronodist <- attrs[intersect(.cd_attrs(), names(attrs))]
  return(fam)
}

#' Attributes of an `epidist_chronodist_model` kept with a fit
#' @return Character vector of attribute names.
#' @keywords internal
.cd_attrs <- function() {
  return(c(
    "delays", "structure", "obs_time", "date_min", "n_err_days",
    "max_delay", "real_time", "primary", "pmiss_by_event",
    "entry", "branches"
  ))
}

#' Distributional parameters of a `chronodist` model
#' @param data An `epidist_chronodist_model`.
#' @return A list with `dpars`, `links`, `lb`, `ub` and `delay` (the
#'   parameter names of each delay).
#' @keywords internal
.cd_dpar_spec <- function(data) {
  delays <- attr(data, "delays")
  delay_dpars <- .delay_dpars(delays)
  links <- unlist(lapply(delays$family, function(f) {
    return(c(f$link, f$other_links))
  }))
  delay_lb <- unlist(lapply(delays$family, function(f) {
    return(c(NA_real_, as.numeric(lapply(f$other_bounds, `[[`, "lb"))))
  }))
  dpars <- c(unlist(delay_dpars), "perror")
  links <- c(links, "logit")
  pmiss <- .cd_pmiss_names(data)
  dpars <- c(dpars, pmiss)
  links <- c(links, rep("logit", length(pmiss)))
  if (identical(attr(data, "primary"), "expgrowth")) {
    dpars <- c(dpars, "pgrowth")
    links <- c(links, "identity")
  }
  if (!is.null(attr(data, "branches"))) {
    dpars <- c(dpars, "prob")
    links <- c(links, "logit")
  }
  lb <- c(delay_lb, rep(NA_real_, length(dpars) - length(delay_lb)))
  ub <- rep(NA_real_, length(dpars))
  is_prob <- dpars %in% c("perror", pmiss, "prob")
  lb[is_prob] <- 0
  ub[is_prob] <- 1
  return(list(
    dpars = dpars, links = links, lb = lb, ub = ub, delay = delay_dpars,
    pmiss = pmiss
  ))
}

#' Missingness dpar names of a `chronodist` model
#' @param data An `epidist_chronodist_model`.
#' @return `character(0)` outside real time, `"pmiss"` when shared, or one
#'   name per event, in event order.
#' @keywords internal
.cd_pmiss_names <- function(data) {
  if (!isTRUE(attr(data, "real_time"))) {
    return(character(0))
  }
  if (isTRUE(attr(data, "pmiss_by_event"))) {
    return(.cd_pmiss_dpars(attr(data, "structure")$events))
  }
  return("pmiss")
}

#' Per-event missingness dpar names
#' @param events Event names.
#' @return `pmiss` followed by the lower case letters of each event name.
#' @keywords internal
.cd_pmiss_dpars <- function(events) {
  key <- gsub("[^a-z]", "", tolower(events))
  if (!all(nzchar(key)) || anyDuplicated(key)) {
    cli::cli_abort(c(
      "Event names must give unique missingness parameter names.",
      i = "They use only the lower case letters of each event name."
    ))
  }
  return(paste0("pmiss", key))
}

#' @method epidist_formula_model epidist_chronodist_model
#' @importFrom epidist epidist_formula_model
#' @export
epidist_formula_model.epidist_chronodist_model <- function(data, formula,
                                                           ...) {
  vint <- toString(.cd_vint_cols(data))
  lhs <- stats::as.formula(
    paste0("y | vreal(n) + vint(", vint, ") ~ .")
  )
  return(stats::update(formula, lhs))
}

#' @method epidist_transform_data_model epidist_chronodist_model
#' @importFrom epidist epidist_transform_data_model
#' @export
epidist_transform_data_model.epidist_chronodist_model <- function(data,
                                                                  family,
                                                                  formula,
                                                                  ...) {
  vars <- setdiff(all.vars(formula$allvars), c("y", "n", .cd_vint_cols(data)))
  covs <- intersect(vars, names(data))
  by_cols <- unique(
    c("y", setdiff(.cd_vint_cols(data), "cd_stratum"), covs)
  )
  agg <- stats::aggregate(
    data["n"],
    by = data[by_cols], FUN = sum, drop = TRUE
  )
  agg <- agg[c(by_cols, "n")]
  # Rows sharing covariates share every distributional parameter, so the
  # delay distributions are computed once per stratum.
  key <- if (length(covs) == 0) {
    rep("1", nrow(agg))
  } else {
    do.call(paste, c(agg[covs], sep = "\r"))
  }
  agg$cd_stratum <- match(key, unique(key))
  attr(agg, "cd_srow") <- match(unique(key), key)
  attrs <- attributes(data)
  for (a in setdiff(names(attrs), c("names", "row.names", "class"))) {
    attr(agg, a) <- attrs[[a]]
  }
  class(agg) <- class(data)
  if (nrow(agg) < nrow(data)) {
    cli::cli_inform(
      "Aggregated {nrow(data)} individuals to {nrow(agg)} unique patterns."
    )
  }
  return(agg)
}

#' @method epidist_model_prior epidist_chronodist_model
#' @importFrom epidist epidist_model_prior
#' @export
epidist_model_prior.epidist_chronodist_model <- function(data, formula, ...) {
  spec <- .cd_dpar_spec(data)
  prior <- list(.delay_priors(attr(data, "delays")))
  prior <- c(prior, list(
    brms::prior_string("normal(-3, 1.5)", class = "Intercept", dpar = "perror")
  ))
  for (dp in spec$pmiss) {
    prior <- c(prior, list(brms::prior_string(
      "normal(-2, 1.5)",
      class = "Intercept", dpar = dp
    )))
  }
  if ("prob" %in% spec$dpars) {
    prior <- c(prior, list(brms::prior_string(
      "normal(0, 1.5)",
      class = "Intercept", dpar = "prob"
    )))
  }
  if ("pgrowth" %in% spec$dpars) {
    prior <- c(prior, list(brms::prior_string(
      "normal(0, 0.1)",
      class = "Intercept", dpar = "pgrowth"
    )))
  }
  return(Reduce(`+`, prior))
}

#' @method epidist_stancode epidist_chronodist_model
#' @importFrom epidist epidist_stancode
#' @export
epidist_stancode.epidist_chronodist_model <- function(data, family, formula,
                                                      ...) {
  st <- attr(data, "structure")
  sv <- brms::stanvar(
    block = "functions",
    scode = primarycensored::pcd_load_stan_functions()
  ) +
    brms::stanvar(block = "functions", scode = .cd_stan_functions()) +
    brms::stanvar(block = "functions", scode = .cd_stan_lpmf(data)) +
    brms::stanvar(x = nrow(st$active), name = "cd_G", scode = "int cd_G;") +
    brms::stanvar(x = ncol(st$active), name = "cd_E", scode = "int cd_E;") +
    brms::stanvar(
      x = st$active, name = "cd_active",
      scode = "array[cd_G, cd_E] int cd_active;"
    ) +
    brms::stanvar(
      x = st$parent, name = "cd_parent",
      scode = "array[cd_G, cd_E] int cd_parent;"
    ) +
    brms::stanvar(
      x = st$pdelay, name = "cd_pdelay",
      scode = "array[cd_G, cd_E] int cd_pdelay;"
    ) +
    brms::stanvar(
      x = st$order, name = "cd_order",
      scode = "array[cd_G, cd_E] int cd_order;"
    ) +
    brms::stanvar(
      x = as.array(st$depth), name = "cd_depth",
      scode = "array[cd_G] int cd_depth;"
    ) +
    brms::stanvar(
      x = length(.cd_srow(data)), name = "cd_S", scode = "int cd_S;"
    ) +
    brms::stanvar(
      x = as.array(.cd_srow(data)), name = "cd_srow",
      scode = "array[cd_S] int cd_srow;"
    ) +
    brms::stanvar(
      x = attr(data, "max_delay"), name = "cd_D", scode = "int cd_D;"
    ) +
    brms::stanvar(
      x = log(attr(data, "n_err_days")), name = "cd_log_nerr",
      scode = "real cd_log_nerr;"
    ) +
    brms::stanvar(
      x = .cd_entry_index(data), name = "cd_entry", scode = "int cd_entry;"
    ) +
    brms::stanvar(
      x = .cd_branch_index(data), name = "cd_bg",
      scode = "array[2] int cd_bg;"
    ) +
    brms::stanvar(
      block = "parameters", scode = "array[0] real primary_params;"
    )
  return(sv)
}

#' The generic `chronodist` Stan functions
#' @return Stan code as a string.
#' @keywords internal
.cd_stan_functions <- function() {
  path <- system.file("stan", "chronodist_functions.stan",
    package = "chronodist"
  )
  return(paste(readLines(path), collapse = "\n"))
}

#' Stratum representative rows
#' @param data An `epidist_chronodist_model`.
#' @return The first row of each stratum.
#' @keywords internal
.cd_srow <- function(data) {
  srow <- attr(data, "cd_srow")
  if (is.null(srow)) srow <- 1L
  return(as.integer(srow))
}

#' The `chronodist` lpmf for a given data set
#'
#' A vectorised lpmf. Each delay's daily pmf is built with `primarycensored`
#' once per stratum of rows sharing their distributional parameters, then
#' every row's recorded dates are passed to `chronodist_ll()` and weighted by
#' how many individuals share them.
#' @param data An `epidist_chronodist_model`.
#' @return Stan code as a string.
#' @keywords internal
.cd_stan_lpmf <- function(data) {
  spec <- .cd_dpar_spec(data)
  delays <- attr(data, "delays")
  n_e <- length(attr(data, "structure")$events)
  n_k <- nrow(delays)
  growth <- identical(attr(data, "primary"), "expgrowth")
  primary <- if (growth) "2, {pgrowth[i]}" else "1, primary_params"
  pmf <- vapply(seq_len(n_k), function(k) {
    fam <- delays$family[[k]]
    # `primarycensored` may take a different parameterisation from the
    # family's own Stan density, as for the Stacy form of gengamma.
    native <- fam$pcd_param
    if (is.null(native)) native <- fam$param
    for (i in seq_along(fam$dpars)) {
      native <- gsub(
        paste0("\\b", fam$dpars[i], "\\b"),
        paste0(spec$delay[[k]][i], "[i]"), native
      )
    }
    return(sprintf(
      paste0(
        "    pmf[s, %d] = primarycensored_sone_pmf_vectorized(",
        "D - 1, 0, D, %d, {%s}, 1, %s);"
      ),
      k, fam$pcd_id, native, primary
    ))
  }, character(1))
  dates <- paste0("d", seq_len(n_e))
  ll_call <- function(path) {
    return(sprintf(
      paste(
        "chronodist_ll({%s}, %s, tobs[i], tref[i], win[i],",
        "pmf[stratum[i]], perror[i], %s, %s, %d, active, parent, pdelay,",
        "order, depth, D, log_nerr, entry)"
      ),
      toString(paste0(dates, "[i]")), path,
      .cd_stan_pmiss(spec$pmiss, n_e), if (growth) "pgrowth[i]" else "0",
      as.integer(growth)
    ))
  }
  return(paste(
    c(
      sprintf(
        "real chronodist_lpmf(array[] int y, %s,",
        toString(paste("vector", spec$dpars))
      ),
      sprintf(
        paste0(
          "    array[] int g, array[] int tobs, array[] int tref, ",
          "array[] int win, %s,"
        ),
        toString(paste("array[] int", dates))
      ),
      "    array[] int stratum, array[] int branch, data array[] real w,",
      "    array[,] int active, array[,] int parent, array[,] int pdelay,",
      "    array[,] int order, array[] int depth, array[] int srow,",
      "    data int D, data real log_nerr, data int entry,",
      "    array[] int bg, array[] real primary_params) {",
      "  int S = size(srow);",
      sprintf("  array[S, %d] vector[D] pmf;", n_k),
      "  for (s in 1:S) {",
      "    int i = srow[s];",
      pmf,
      "  }",
      "  int G = size(depth);",
      "  array[S, G] real lnorm = rep_array(0, S, G);",
      "  if (entry > 0) {",
      "    for (s in 1:S) {",
      "      int i = srow[s];",
      "      for (h in 1:G) {",
      sprintf(
        paste(
          "        lnorm[s, h] = chronodist_entry_lnorm(pmf[s], parent[h],",
          "pdelay[h], entry, depth[h], win[i], %s, %d, D);"
        ),
        if (growth) "pgrowth[i]" else "0", as.integer(growth)
      ),
      "      }",
      "    }",
      "  }",
      "  real tgt = 0;",
      "  for (i in 1:size(y)) {",
      "    int b = branch[i];",
      "    int ga = b == 0 ? g[i] : bg[b == 2 ? 2 : 1];",
      sprintf("    real lla = %s;", ll_call("ga")),
      "    if (b == 0) {",
      "      tgt += w[i] * (lla - lnorm[stratum[i], ga]);",
      "    } else {",
      sprintf("      real llb = b == 3 ? %s : 0;", ll_call("bg[2]")),
      sprintf(
        "      tgt += w[i] * chronodist_branch_ll(b, %s, lla, llb,",
        if ("prob" %in% spec$dpars) "prob[i]" else "0.5"
      ),
      "        lnorm[stratum[i], bg[1]], lnorm[stratum[i], bg[2]]);",
      "    }",
      "  }",
      "  return tgt;",
      "}"
    ),
    collapse = "\n"
  ))
}

#' Stan expression for the missingness vector of row `i`
#' @param pmiss Missingness dpar names, as in [.cd_pmiss_names()].
#' @param n_e Number of events.
#' @return Stan code giving a vector with one probability per event, or `-1`
#'   for every event outside real time.
#' @keywords internal
.cd_stan_pmiss <- function(pmiss, n_e) {
  if (length(pmiss) == 0) {
    return(sprintf("rep_vector(-1, %d)", n_e))
  }
  if (length(pmiss) == 1) {
    return(sprintf("rep_vector(%s[i], %d)", pmiss, n_e))
  }
  return(sprintf("[%s]'", toString(paste0(pmiss, "[i]"))))
}
