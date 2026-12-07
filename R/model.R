#' The `chronodist` model as an `epidist` model type
#'
#' `chronodist` registers a model for line lists with several event dates per
#' individual as an [epidist::epidist()] model type. The model follows
#' `chronofix`. True event dates are linked by delays on a tree. A recorded
#' date is wrong with probability `perror`, in which case its error family
#' sets where it falls (see [chronodist_family()]). Dates may be missing.
#' Rather than sampling the true dates and error indicators, the likelihood
#' sums over them, in closed form
#' for trees of depth one or two and on a daily grid otherwise, so the model
#' can be fitted by `brms` with Hamiltonian Monte Carlo.
#'
#' The distributional parameters are, for each delay, its location and second
#' parameter (see [chronodist_delays()]), `perror` and `pmiss` (logit
#' link), an offset to each for every event, `perror<event>` and
#' `pmiss<event>` (identity link, on the logit scale), the parameters of the
#' error family (`errorscale`, `errorsd` and the mixing weights
#' `errortheta<family>`, see [chronodist_family()]), `pgrowth` (identity
#' link, with `primary = "expgrowth"`) and `lroot`, the log root curve (with
#' `primary = "curve"`). Each takes a `brms` formula, for example
#' `brms::bf(mu ~ 1, muhd ~ age, perror ~ site)`. The `perror` and `pmiss`
#' formulas apply to every event. An offset's formula adds terms for its
#' event alone, for example `brms::bf(mu ~ 1, pmiss ~ site, pmisshosp ~ age)`.
#' An offset is fixed at `0` unless the formula names it.
#'
#' Every delay is discretised to daily dates with the double censored
#' distributions of `primarycensored`, truncated at `max_delay`. Chaining
#' daily distributions through an unrecorded intermediate event ignores the
#' time within that day, which is an approximation.
#'
#' @name chronodist-model
#' @family chronodist_model
NULL

#' Create the model-specific component of the `chronodist` custom family
#'
#' Sets each delay's family and the error family from [chronodist_family()],
#' and builds the `brms` custom family with every distributional parameter of
#' the model (see [chronodist-model]).
#'
#' @inheritParams epidist::epidist_family_model
#' @param ... Not used.
#' @returns A `brms` custom family object.
#' @family chronodist_model
#' @method epidist_family_model epidist_chronodist_model
#' @importFrom epidist epidist_family_model
#' @export
epidist_family_model.epidist_chronodist_model <- function(data, family, ...) {
  delays <- attr(data, "delays")
  attr(data, "delays") <- .cd_set_families(
    delays, .cd_delay_families(family, delays)
  )
  error <- .cd_error_or_uniform(family$error)
  attr(data, "error") <- .cd_check_error(error)
  attr(data, "error_reach") <- .cd_error_reach(error)
  spec <- .cd_dpar_spec(data)
  n_vint <- length(.cd_vint_cols(attr(data, "structure")))
  fam <- brms::custom_family(
    "chronodist",
    dpars = spec$dpars, links = spec$links,
    lb = spec$lb, ub = spec$ub,
    type = "int",
    # The row data are sliced to the rows brms passes to the likelihood, so
    # the same call works with and without `reduce_sum` threading.
    vars = c(
      paste0("vint", seq_len(n_vint), "[start:end]"), "vreal1[start:end]",
      "cd_active", "cd_parent", "cd_pdelay", "cd_order", "cd_depth",
      "cd_reach", "cd_srange", "cd_spaths", "cd_spmf", "cd_D", "cd_Dk",
      "cd_NF", "cd_entry",
      "cd_pairs", "cd_pair",
      "cd_closed", "cd_lags", "cd_tails", "cd_lagid", "cd_tailid",
      "cd_cfcol", "cd_root", "cd_basis", "cd_offset", "cd_far", "cd_late",
      "cd_mpat", "cd_kids",
      "cd_below", "start", "primary_params",
      if (identical(attr(data, "primary"), "curve")) "cd_lq"
    ),
    loop = FALSE,
    log_lik = .cd_log_lik,
    posterior_predict = .cd_posterior_predict
  )
  fam$chronodist <- c(.cd_info(data), list(spec = spec))
  # Dispatches `epidist::epidist_delay_family()`.
  class(fam) <- c("chronodist_family", class(fam))
  return(fam)
}

#' Attributes of an `epidist_chronodist_model` kept with a fit
#' @return Character vector of attribute names.
#' @keywords internal
.cd_attrs <- function() {
  return(c(
    "delays", "structure", "obs_time", "date_min",
    "max_delay", "primary",
    "entry", "cd_W", "root_lq", "cd_fixed", "error", "error_reach"
  ))
}

#' The settings of a `chronodist` model
#'
#' The settings are the attributes named in [.cd_attrs()]. Data keep them
#' as attributes. The family keeps them in `chronodist`, as do a fit and a
#' `brmsprep` through their family.
#' @param x An `epidist_chronodist_model`, or anything
#'   [.cd_family_info()] takes.
#' @param fit `NULL`, or anything [.cd_family_info()] takes. Its delays,
#'   which carry the fitted families, replace those of `x`.
#' @return A named list.
#' @keywords internal
.cd_info <- function(x, fit = NULL) {
  info <- if (is.data.frame(x)) attributes(x) else .cd_family_info(x)
  info <- info[intersect(.cd_attrs(), names(info))]
  if (!is.null(fit)) {
    fam <- .cd_family_info(fit)
    info[c("delays", "error", "error_reach")] <- fam[
      c("delays", "error", "error_reach")
    ]
  }
  return(info)
}

#' What the `chronodist` family keeps of a model
#'
#' @param x A `chronodist` family, or an object with one as its `family`,
#'   such as a `brmsfit` or a `brmsprep`.
#' @return The settings in [.cd_attrs()] and `spec`, the output of
#'   [.cd_dpar_spec()].
#' @keywords internal
.cd_family_info <- function(x) {
  # A family's own `family` element is its name.
  fam <- if (is.list(x$family)) x$family else x
  info <- fam$chronodist
  if (is.null(info)) {
    cli::cli_abort(
      "Not from an {.cls epidist_chronodist_model}: no settings in the family."
    )
  }
  return(info)
}

#' Set attributes from a list
#'
#' @param x An object.
#' @param attrs A named list of attributes.
#' @param overwrite Whether to replace attributes `x` already has.
#' @return `x` with the attributes set.
#' @keywords internal
.cd_set_attrs <- function(x, attrs, overwrite = TRUE) {
  for (a in names(attrs)) {
    if (overwrite || is.null(attr(x, a))) attr(x, a) <- attrs[[a]]
  }
  return(x)
}

#' Attributes of a data frame other than its names, row names and class
#'
#' @param x A data frame.
#' @return A named list.
#' @keywords internal
.cd_extra_attrs <- function(x) {
  attrs <- attributes(x)
  return(attrs[setdiff(names(attrs), c("names", "row.names", "class"))])
}

#' Distributional parameters of a `chronodist` model
#' @param data An `epidist_chronodist_model`.
#' @return A list with `dpars`, `links`, `lb`, `ub`, `delay` (the
#'   parameter names of each delay) and `offsets` (the per-event offsets of
#'   `perror` and `pmiss`, from [.cd_offset_dpars()]).
#' @keywords internal
.cd_dpar_spec <- function(data) {
  delays <- attr(data, "delays")
  delay_dpars <- .cd_delay_dpars(delays)
  links <- unlist(lapply(delays$family, function(f) {
    return(c(f$link, f$other_links))
  }))
  delay_lb <- unlist(lapply(delays$family, function(f) {
    return(c(NA_real_, as.numeric(lapply(f$other_bounds, `[[`, "lb"))))
  }))
  offsets <- .cd_offset_dpars(attr(data, "structure")$events)
  offset_dpars <- unlist(offsets, use.names = FALSE)
  err <- .cd_error_dpars(.cd_error(data))
  dpars <- c(unlist(delay_dpars), "perror", err$dpars, "pmiss", offset_dpars)
  links <- c(
    links, "logit", err$links, "logit", rep("identity", length(offset_dpars))
  )
  primary <- epidist::epidist_primary(.cd_primary_name(data))
  lb <- c(delay_lb, rep(NA_real_, length(dpars) - length(delay_lb)))
  ub <- rep(NA_real_, length(dpars))
  dpars <- c(dpars, primary$dpars)
  links <- c(links, primary$links)
  lb <- c(lb, as.numeric(lapply(primary$bounds, `[[`, "lb")))
  ub <- c(ub, as.numeric(lapply(primary$bounds, `[[`, "ub")))
  if (.cd_smooth_curve(data)) {
    dpars <- c(dpars, "lroot")
    links <- c(links, "identity")
    lb <- c(lb, NA_real_)
    ub <- c(ub, NA_real_)
  }
  prob <- dpars %in% c("perror", "pmiss")
  lb[prob] <- 0
  ub[prob] <- 1
  if (anyDuplicated(dpars)) {
    cli::cli_abort(c(
      "Distributional parameter names must be unique.",
      x = "{.val {unique(dpars[duplicated(dpars)])}} {?is/are} repeated.",
      i = "Rename the events or delays."
    ))
  }
  lb[dpars %in% err$sizes] <- 0
  return(list(
    dpars = dpars, links = links, lb = lb, ub = ub, delay = delay_dpars,
    offsets = offsets, error = err
  ))
}

#' The error family of a `chronodist` model
#' @param data An `epidist_chronodist_model`.
#' @return The error family, as in [chronodist_family()]. Data without one
#'   have uniform errors.
#' @keywords internal
.cd_error <- function(data) {
  return(.cd_error_or_uniform(attr(data, "error")))
}

#' An error family, uniform when none is given
#' @param error An error family, as in [chronodist_family()], or `NULL`.
#' @return `error`, or `"uniform"` when it is `NULL`.
#' @keywords internal
.cd_error_or_uniform <- function(error) {
  if (is.null(error)) {
    return("uniform")
  }
  return(error)
}

#' Distributional parameters of an error family
#'
#' A Laplace kernel takes `errorscale` and a normal kernel `errorsd`, each
#' with a log link. A mixture takes a mixing weight for each family but the
#' first, which is the reference, as in [brms::mixture()]. The weights are
#' named by family, such as `errorthetalaplace`, as `brms` keeps names that
#' end in a number for its own mixtures.
#' @param error The error family, as in [chronodist_family()].
#' @return A list of `dpars` and `links`, the `sizes` (the kernel
#'   parameters) and `size`, the kernel parameter of each family (`NA` for
#'   `"uniform"`), and `theta`, the mixing weight of each family (`NA` for
#'   the first).
#' @keywords internal
.cd_error_dpars <- function(error) {
  size <- c(uniform = NA_character_, laplace = "errorscale", normal = "errorsd")
  size <- unname(size[error])
  theta <- c(NA_character_, sprintf("errortheta%s", error[-1]))
  sizes <- size[!is.na(size)]
  thetas <- theta[!is.na(theta)]
  return(list(
    dpars = c(sizes, thetas),
    links = c(rep("log", length(sizes)), rep("identity", length(thetas))),
    sizes = sizes, size = size, theta = theta
  ))
}

#' Mixing weights of an error mixture
#'
#' A softmax with the first family as reference, whose linear predictor is
#' 0, as in [brms::mixture()].
#' @param eta A draw by family matrix of the linear predictors of every
#'   family but the first, or a vector for one family.
#' @return A draw by family matrix of weights that sum to one, the first
#'   family first.
#' @keywords internal
.cd_softmax_theta <- function(eta) {
  eta <- cbind(0, eta)
  eta <- eta - apply(eta, 1, max)
  return(exp(eta) / rowSums(exp(eta)))
}

#' Largest shift of an error kernel
#'
#' Where each kernel falls below 1% of its peak at the median of the default
#' intercept prior of its parameter: `s log(100)` for a Laplace kernel of
#' scale `s` and `sd sqrt(2 log(100))` for a normal kernel, rounded up. A
#' mixture takes the largest. The reach is data in Stan, so it is set when
#' the family is built, from the default prior.
#' @param error The error family, as in [chronodist_family()].
#' @return The reach in days, `0` without a kernel.
#' @keywords internal
.cd_error_reach <- function(error) {
  reach <- 0L
  if ("laplace" %in% error) {
    s <- exp(.cd_prior_median("errorscale"))
    reach <- max(reach, as.integer(ceiling(s * log(100))))
  }
  if ("normal" %in% error) {
    s <- exp(.cd_prior_median("errorsd"))
    reach <- max(reach, as.integer(ceiling(s * sqrt(2 * log(100)))))
  }
  return(reach)
}

#' Reach of a model's error kernels
#' @param data An `epidist_chronodist_model`.
#' @return The `error_reach` attribute, or the reach of its error family.
#' @keywords internal
.cd_error_reach_of <- function(data) {
  reach <- attr(data, "error_reach")
  if (is.null(reach)) reach <- .cd_error_reach(.cd_error(data))
  return(reach)
}

#' Indices that are missing as zero
#' @param x An integer vector with `NA` for none.
#' @return `x` with `NA` replaced by `0`.
#' @keywords internal
.cd_or_zero <- function(x) {
  x[is.na(x)] <- 0L
  return(x)
}

#' Median of a parameter's default normal prior, on the link scale
#' @param dpar A parameter with a default prior in [.cd_priors()].
#' @return The prior mean.
#' @keywords internal
.cd_prior_median <- function(dpar) {
  prior <- str2lang(.cd_priors()[[dpar]])
  return(eval(prior[[2]], baseenv()))
}

#' Whether a `chronodist` model has a smooth root curve
#' @param data An `epidist_chronodist_model`.
#' @return `TRUE` with `primary = "curve"`, and `FALSE` otherwise or for a
#'   fixed root curve.
#' @keywords internal
.cd_smooth_curve <- function(data) {
  return(
    identical(attr(data, "primary"), "curve") &&
      is.null(attr(data, "root_lq"))
  )
}

#' Per-event offset parameter names
#'
#' Each event has an offset to `perror` and to `pmiss` on the logit scale.
#' @param events Event names.
#' @return A list with `perror` and `pmiss`, each the parameter name
#'   followed by the lower case letters of each event name, in event order.
#' @keywords internal
.cd_offset_dpars <- function(events) {
  key <- .cd_name_key(events)
  if (!all(nzchar(key)) || anyDuplicated(key)) {
    cli::cli_abort(c(
      "Event names must give unique offset parameter names.",
      i = paste(
        "They use only the lower case letters of each event name.",
        "Rename the events."
      )
    ))
  }
  return(list(perror = paste0("perror", key), pmiss = paste0("pmiss", key)))
}

#' Parameters fixed unless the formula names them
#'
#' The one list of distributional parameters that are fixed at a value
#' unless the model formula frees them. [.cd_fix_dpars()] applies it when
#' the formula is built. Each per-event offset of `perror` and `pmiss` is
#' fixed at `0`, and freed by a formula of its own. When every row has
#' `obs_time = Inf`, `pmiss` is fixed at `0.5` too (see
#' [.cd_untruncated()]), and freed by a formula for it or for any of its
#' offsets. Add a parameter here to make it optional in the
#' same way.
#' @param data An `epidist_chronodist_model`.
#' @return A named list, one element per parameter, each a list with
#'   `value`, the value it is fixed at, and `freed_by`, the parameters whose
#'   formulas free it.
#' @keywords internal
.cd_fixed_dpars <- function(data) {
  offsets <- unlist(
    .cd_offset_dpars(attr(data, "structure")$events),
    use.names = FALSE
  )
  out <- lapply(offsets, function(dp) {
    return(list(value = 0, freed_by = dp))
  })
  names(out) <- offsets
  if (.cd_untruncated(data)) {
    # Without truncation pmiss only adds a constant to the log likelihood,
    # so the value it is fixed at does not matter.
    # Naming an offset frees pmiss too, so the offset has a rate to shift.
    pmiss_offsets <- .cd_offset_dpars(attr(data, "structure")$events)$pmiss
    out$pmiss <- list(value = 0.5, freed_by = c("pmiss", pmiss_offsets))
  }
  return(out)
}

#' Whether no row of a line list is truncated
#'
#' Without truncation every unrecorded event has happened, so the
#' likelihood is `pmiss` to the number of unrecorded events, times
#' `1 - pmiss` to the number recorded, over the probability of a recorded
#' date, times a part that does not depend on `pmiss`. `pmiss` then does not
#' inform the delays, the error probability or the true dates, and fixing it
#' only adds a constant to the log likelihood.
#' @param data An `epidist_chronodist_model`.
#' @return `TRUE` when every row has `obs_time = Inf`.
#' @keywords internal
.cd_untruncated <- function(data) {
  return(all(.cd_is_inf(data$cd_tobs)))
}

#' Fix parameters unless the formula frees them
#'
#' A parameter in `fixed` is fixed at its value unless the formula gives it
#' a formula or a value of its own, or a parameter that frees it has a
#' formula or is fixed at a value other than its default.
#' @param formula The model formula.
#' @param fixed A list as returned by [.cd_fixed_dpars()].
#' @return The formula, with each parameter it does not free in `pfix`.
#' @keywords internal
.cd_fix_dpars <- function(formula, fixed) {
  frees <- function(dpar) {
    value <- formula$pfix[[dpar]]
    default <- fixed[[dpar]]$value
    return(
      !is.null(formula$pforms[[dpar]]) ||
        (!is.null(value) && !isTRUE(value == default))
    )
  }
  for (dpar in names(fixed)) {
    given <- !is.null(formula$pforms[[dpar]]) ||
      !is.null(formula$pfix[[dpar]])
    if (!given && !any(vapply(fixed[[dpar]]$freed_by, frees, logical(1)))) {
      formula$pfix[[dpar]] <- fixed[[dpar]]$value
    }
  }
  return(formula)
}

#' Whether a fixed parameter value is zero
#'
#' The one test of whether an offset is fixed at zero, used by the Stan
#' code and by post-processing, so both skip the same offsets.
#' @param x A fixed value, or `NULL` for a parameter that is not fixed.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.cd_is_zero <- function(x) {
  return(is.numeric(x) && length(x) > 0 && all(x == 0))
}

#' Parameters a `chronodist` model fixes
#'
#' @param data An `epidist_chronodist_model`. Its `cd_fixed` attribute,
#'   set by [epidist::epidist_transform_data()] from the formula, holds the
#'   parameters fixed and their values. Without it, the defaults of
#'   [.cd_fixed_dpars()] are used, as for a formula that frees none.
#' @return A named list of fixed values.
#' @keywords internal
.cd_fixed <- function(data) {
  fixed <- attr(data, "cd_fixed")
  if (is.null(fixed)) {
    fixed <- lapply(.cd_fixed_dpars(data), `[[`, "value")
  }
  return(fixed)
}

#' Define the model-specific component of the `chronodist` custom formula
#'
#' Adds the variables the likelihood reads from the data, and fixes the
#' distributional parameters the formula leaves out, such as offsets it does
#' not name.
#'
#' @inheritParams epidist::epidist_formula_model
#' @param ... Not used.
#' @returns A `brmsformula` object.
#' @family chronodist_model
#' @method epidist_formula_model epidist_chronodist_model
#' @importFrom epidist epidist_formula_model
#' @export
epidist_formula_model.epidist_chronodist_model <- function(data, formula,
                                                           ...) {
  vint <- toString(.cd_vint_cols(attr(data, "structure")))
  lhs <- stats::as.formula(
    paste0("y | vreal(n) + vint(", vint, ") ~ .")
  )
  formula <- stats::update(formula, lhs)
  formula <- .cd_fix_dpars(formula, .cd_fixed_dpars(data))
  if (.cd_smooth_curve(data)) {
    if (is.null(formula$pforms$lroot)) {
      # Three basis functions. A curve's window has at least three days.
      formula <- formula + brms::lf(lroot ~ s(root_day, k = 3))
    }
    formula$pforms$lroot <- .cd_inline_curve_vars(formula$pforms$lroot)
    .cd_check_curve_formula(formula$pforms$lroot)
  }
  return(formula)
}

#' Put the values of variables into the formula of a smooth root curve
#'
#' The curve's basis is built away from the user's environment, so a
#' variable such as `k` in `s(root_day, k = k)` would not be found there.
#' Numeric variables found in the formula's environment are replaced by
#' their values.
#' @param f The `lroot` formula.
#' @return The formula with those variables replaced.
#' @keywords internal
.cd_inline_curve_vars <- function(f) {
  env <- environment(f)
  vars <- setdiff(all.vars(f), c("lroot", "root_day"))
  vals <- Filter(
    is.numeric,
    mget(vars, envir = env, inherits = TRUE, ifnotfound = list(NULL))
  )
  if (length(vals) == 0) {
    return(f)
  }
  out <- do.call(substitute, list(f, vals))
  return(stats::as.formula(out, env = env))
}

#' Check the formula of a smooth root curve
#'
#' The curve is computed once on the days of its window from the smooths'
#' basis (see [.cd_stan_lq()]), so it takes only smooths of `root_day`.
#' @param f The `lroot` formula.
#' @return `NULL`, invisibly. Errors otherwise.
#' @keywords internal
.cd_check_curve_formula <- function(f) {
  extra <- setdiff(all.vars(f), c("lroot", "root_day"))
  if (length(extra) > 0) {
    cli::cli_abort(c(
      "The root curve {.code lroot} can only depend on {.code root_day}.",
      x = "It uses {.val {extra}}."
    ))
  }
  smooths <- attr(stats::terms(f), "term.labels")
  if (length(smooths) == 0 || !all(grepl("^(s|t2)\\(", smooths))) {
    cli::cli_abort(c(
      "The root curve {.code lroot} must be made of smooths, such as
      {.code s(root_day)}.",
      x = "It has {.val {smooths}}."
    ))
  }
  return(invisible(NULL))
}

#' Transform data for the `chronodist` model
#'
#' Records the delay and error families on the data, and groups rows that
#' share a likelihood so each is evaluated once, with a weight `n`.
#'
#' @inheritParams epidist::epidist_transform_data_model
#' @param ... Not used.
#' @returns An `epidist_chronodist_model` object, ready for `brms`.
#' @family chronodist_model
#' @method epidist_transform_data_model epidist_chronodist_model
#' @importFrom epidist epidist_transform_data_model
#' @export
epidist_transform_data_model.epidist_chronodist_model <- function(data,
                                                                  family,
                                                                  formula,
                                                                  ...) {
  # The delay families were resolved with the family, and the prior and
  # Stan code read them from the data.
  data <- .cd_set_attrs(data, .cd_info(data, family))
  # The Stan code takes a fixed parameter as one value.
  attr(data, "cd_fixed") <- as.list(formula$pfix)
  vint <- .cd_vint_cols(attr(data, "structure"))
  vars <- setdiff(
    all.vars(brms::brmsterms(formula)$allvars),
    c("y", "n", vint)
  )
  covs <- intersect(vars, names(data))
  by_cols <- unique(c("y", setdiff(vint, "cd_stratum"), covs))
  agg <- .cd_aggregate(data, by_cols)
  # The root curve is shared by every row, so the day of its window does
  # not split rows into strata.
  agg <- .cd_order_strata(agg, data, formula, setdiff(covs, "root_day"))
  if (.cd_smooth_curve(data)) {
    agg <- rbind(agg, .cd_window_rows(agg, attr(data, "cd_W")))
  }
  agg <- .cd_set_attrs(agg, .cd_extra_attrs(data))
  class(agg) <- class(data)
  n_agg <- sum(agg$n > 0)
  if (n_agg < nrow(data)) {
    cli::cli_inform(
      "Aggregated {nrow(data)} individuals to {n_agg} unique patterns."
    )
  }
  return(agg)
}

#' Sum the rows of a data set that share every model column
#' @param data An `epidist_chronodist_model`.
#' @param by_cols The columns rows must share.
#' @return A data frame with `by_cols` and `n`, the number of individuals.
#' @keywords internal
.cd_aggregate <- function(data, by_cols) {
  agg <- stats::aggregate(
    data["n"],
    by = data[by_cols], FUN = sum, drop = TRUE
  )
  return(agg[c(by_cols, "n")])
}

#' Sort aggregated rows into strata
#'
#' Rows sharing covariates share every distributional parameter, so the
#' delay distributions are computed once per stratum. The normaliser and
#' the range of wrong dates also depend on the row's root window, and on
#' whether it is truncated. Rows are sorted by stratum, so a threaded slice
#' touches few strata. Strata are ordered by each delay's pmf, fewest pmfs
#' first, so neighbouring strata share most of them and the lpmf rebuilds a
#' delay's pmf only when it changes.
#' @param agg Aggregated rows from [.cd_aggregate()].
#' @param data The `epidist_chronodist_model` behind them.
#' @param formula The model formula.
#' @param covs The covariates that split rows into strata.
#' @return `agg` sorted, with `cd_stratum` and the attributes `cd_srow`, the
#'   first row of each stratum, and `cd_spmf`, the pmf of each delay in each
#'   stratum.
#' @keywords internal
.cd_order_strata <- function(agg, data, formula, covs) {
  key <- .cd_key(c(covs, "cd_win"), agg)
  key <- paste(key, .cd_is_inf(agg$cd_tobs), sep = "\r")
  # Each delay's pmf depends only on the covariates of its own parameters.
  dkey <- lapply(.cd_delay_vars(data, formula, covs), .cd_key, data = agg)
  first <- function(k) {
    return(match(k, unique(k)))
  }
  n_pmf <- vapply(dkey, function(k) length(unique(k)), integer(1))
  ord <- do.call(
    order, c(lapply(dkey[order(n_pmf)], first), list(first(key)))
  )
  agg <- agg[ord, , drop = FALSE]
  key <- key[ord]
  rownames(agg) <- NULL
  agg$cd_stratum <- match(key, unique(key))
  srow <- match(unique(key), key)
  attr(agg, "cd_srow") <- srow
  attr(agg, "cd_spmf") <- matrix(
    vapply(dkey, function(k) first(k[ord])[srow], integer(length(srow))),
    nrow = length(srow)
  )
  return(agg)
}

#' Key of each row from some of its columns
#' @param data A data frame.
#' @param cols Column names.
#' @return A character vector, `"1"` for every row without columns.
#' @keywords internal
.cd_key <- function(cols, data) {
  if (length(cols) == 0) {
    return(rep("1", nrow(data)))
  }
  return(do.call(paste, c(unname(as.list(data[cols])), sep = "\r")))
}

#' Covariates each delay's pmf depends on
#'
#' The covariates of the formulas of the delay's own parameters, and with
#' `primary = "expgrowth"` those of `pgrowth`, which shapes every pmf. A
#' non-linear formula takes every covariate.
#' @param data An `epidist_chronodist_model`.
#' @param formula The model formula.
#' @param covs Every covariate of the model.
#' @return A list with the covariates of each delay.
#' @keywords internal
.cd_delay_vars <- function(data, formula, covs) {
  bterms <- brms::brmsterms(formula)$dpars
  vars_of <- function(dpars) {
    out <- lapply(dpars, function(dp) {
      bt <- bterms[[dp]]
      if (is.null(bt)) {
        return(character(0))
      }
      if (!inherits(bt, "btl")) {
        return(covs)
      }
      return(intersect(all.vars(bt$allvars), covs))
    })
    return(unique(unlist(out)))
  }
  primary <- epidist::epidist_primary(.cd_primary_name(data))
  spec <- .cd_dpar_spec(data)
  return(lapply(spec$delay, function(dpars) {
    return(vars_of(c(dpars, primary$dpars)))
  }))
}

#' Default priors of the `chronodist` model
#'
#' The one place the model's default priors are set, on the link scale of
#' each parameter. They are listed in [as_epidist_chronodist_model()].
#' @return A named list of prior strings: `delay_mu`, `delay_other`,
#'   `perror`, `errorscale`, `errorsd`, `errortheta` (each mixing weight),
#'   `pmiss`, `offset` (each per-event offset of `perror` and `pmiss`),
#'   `pgrowth` and `lroot_sds`.
#' @keywords internal
.cd_priors <- function() {
  return(list(
    delay_mu = "normal(1.5, 1)",
    delay_other = "normal(0, 1)",
    perror = "normal(-3, 1.5)",
    errorscale = "normal(log(3), 0.5)",
    errorsd = "normal(log(3), 0.5)",
    errortheta = "logistic(0, 1)",
    pmiss = "normal(-2, 1.5)",
    offset = "normal(0, 1)",
    pgrowth = "normal(0, 0.25)",
    lroot_sds = "normal(0, 1)"
  ))
}

#' Default priors for the `chronodist` model
#'
#' The priors of every delay's parameters, the error and missingness
#' probabilities and their offsets, the error family, and `pgrowth` and the
#' root curve where the model has them. They are listed in
#' [as_epidist_chronodist_model()]. Change them with the `prior` argument of
#' [epidist::epidist()].
#'
#' @inheritParams epidist::epidist_model_prior
#' @param formula The model's formula, from [epidist::epidist_formula()].
#' @param ... Not used.
#' @returns A `brmsprior` object.
#' @family chronodist_model
#' @method epidist_model_prior epidist_chronodist_model
#' @importFrom epidist epidist_model_prior
#' @export
epidist_model_prior.epidist_chronodist_model <- function(data, formula, ...) {
  spec <- .cd_dpar_spec(data)
  defaults <- .cd_priors()
  intercept <- function(dpar, prior = defaults[[dpar]]) {
    return(brms::prior_string(prior, class = "Intercept", dpar = dpar))
  }
  # Every offset gets a prior here. epidist drops the priors of those the
  # formula fixes.
  prior <- c(
    list(
      .cd_delay_priors(attr(data, "delays")), intercept("perror"),
      intercept("pmiss")
    ),
    lapply(spec$error$sizes, intercept),
    lapply(spec$error$theta[-1], intercept, prior = defaults$errortheta),
    lapply(unlist(spec$offsets), intercept, prior = defaults$offset)
  )
  if ("pgrowth" %in% spec$dpars) {
    prior <- c(prior, list(intercept("pgrowth")))
  }
  if ("lroot" %in% spec$dpars) {
    # The curve is normalised over its window, so its level has no effect.
    prior <- c(prior, list(
      intercept("lroot", "constant(0)"),
      brms::prior_string(defaults$lroot_sds, class = "sds", dpar = "lroot")
    ))
  }
  return(Reduce(`+`, prior))
}

#' The `chronodist` likelihood as Stan code for `brms`
#'
#' The Stan functions of the likelihood and the data it needs, as `brms`
#' stan variables.
#'
#' @inheritParams epidist::epidist_stancode
#' @param family The model's family, from [epidist::epidist_family()].
#' @param formula The model's formula, from [epidist::epidist_formula()].
#' @param ... Not used.
#' @returns A `stanvars` object.
#' @family chronodist_model
#' @method epidist_stancode epidist_chronodist_model
#' @importFrom epidist epidist_stancode
#' @export
epidist_stancode.epidist_chronodist_model <- function(data, family, formula,
                                                      ...) {
  st <- attr(data, "structure")
  seq_pairs <- .cd_pairs(st)
  ix <- .cd_data_index(data)
  tabs <- .cd_tables(
    st, nrow(attr(data, "delays")), any(ix$far[data$n > 0] == 0L), seq_pairs
  )
  strata <- .cd_strata(data)
  kids <- .cd_kids(st)
  # Integer data: scalars, then arrays with their dimensions. The arrays are
  # passed to the lpmf in this order.
  scalars <- list(
    cd_G = nrow(st$active), cd_E = ncol(st$active),
    cd_S = length(.cd_srow(data)), cd_K = ncol(strata$pmf),
    cd_D = max(attr(data, "max_delay")),
    cd_entry = .cd_entry_index(attr(data, "entry"), st),
    cd_P = nrow(seq_pairs$pairs), cd_NL = nrow(tabs$lags),
    cd_NR = nrow(tabs$tails), cd_NB = nrow(tabs$lagid),
    cd_NF = as.integer(nrow(st$active) * 2L^ncol(st$active))
  )
  arrays <- list(
    cd_active = list(st$active, "cd_G, cd_E"),
    cd_parent = list(st$parent, "cd_G, cd_E"),
    cd_pdelay = list(st$pdelay, "cd_G, cd_E"),
    cd_order = list(st$order, "cd_G, cd_E"),
    cd_depth = list(as.array(st$depth), "cd_G"),
    cd_reach = list(as.array(.cd_reach(st, attr(data, "max_delay"))), "cd_G"),
    cd_Dk = list(as.array(unname(attr(data, "max_delay"))), "cd_K"),
    cd_srange = list(strata$range, "cd_S, 2"),
    cd_spaths = list(strata$paths, "cd_S, cd_G"),
    cd_spmf = list(strata$pmf, "cd_S, cd_K"),
    cd_pairs = list(seq_pairs$pairs, "cd_P, 2"),
    cd_pair = list(seq_pairs$index, "cd_G, cd_E"),
    cd_closed = list(as.array(seq_pairs$closed), "cd_G"),
    cd_lags = list(tabs$lags, "cd_NL, 2"),
    cd_tails = list(tabs$tails, "cd_NR, 2"),
    cd_lagid = list(tabs$lagid, "cd_NB, cd_NB"),
    cd_tailid = list(tabs$tailid, "cd_NB, cd_NB + 1"),
    cd_cfcol = list(ix$cfcol, "N, cd_E"),
    cd_root = list(ix$root, "N, 2"),
    cd_basis = list(ix$basis, "N, 2, 5"),
    cd_offset = list(ix$offset, "N, 2, 5"),
    cd_far = list(as.array(ix$far), "N"),
    cd_late = list(as.array(ix$late), "N"),
    cd_mpat = list(ix$mpat, "N, 3"),
    cd_kids = list(kids$kids, "cd_G, cd_E"),
    cd_below = list(kids$below, "cd_G, cd_E")
  )
  sv <- Reduce(`+`, c(
    list(
      .cd_version_stanvar(),
      brms::stanvar(block = "functions", scode = .cd_pcd_stan_functions()),
      brms::stanvar(block = "functions", scode = .cd_stan_functions()),
      brms::stanvar(block = "functions", scode = .cd_stan_lpmf(data))
    ),
    lapply(names(scalars), function(name) {
      return(brms::stanvar(
        x = scalars[[name]], name = name, scode = sprintf("int %s;", name)
      ))
    }),
    unname(Map(function(name, a) {
      return(.cd_int_array_stanvar(a[[1]], name, a[[2]]))
    }, names(arrays), arrays)),
    list(
      brms::stanvar(
        block = "parameters", scode = "array[0] real primary_params;",
        pll_args = "array[] real primary_params"
      ),
      # With threading brms passes `start` and `end` to the likelihood.
      # Without it, the likelihood takes every row.
      brms::stanvar(
        block = "model", position = "start",
        scode = "int start = 1;\n  int end = N;"
      )
    )
  ))
  if (identical(attr(data, "primary"), "curve")) {
    sv <- sv + .cd_stan_lq(data, formula)
  }
  return(sv)
}

#' The root curve as Stan code
#'
#' The log root curve `cd_lq`, normalised over the root window, is computed
#' once per log density evaluation and passed to every slice of the
#' likelihood, so it works with `reduce_sum` threading. A fixed curve is
#' data. A smooth curve is the `lroot` smooths on the rows that hold the
#' days of the window, from the basis `brms` builds for them. Its
#' intercept is left out, as normalising removes it.
#' @param data An `epidist_chronodist_model` after
#'   [epidist::epidist_transform_data()].
#' @param formula The model formula.
#' @return A `stanvars` object.
#' @keywords internal
.cd_stan_lq <- function(data, formula) {
  W <- attr(data, "cd_W")
  sv <- brms::stanvar(x = W, name = "cd_W", scode = "int cd_W;")
  if (!.cd_smooth_curve(data)) {
    return(sv + brms::stanvar(
      x = as.array(attr(data, "root_lq")), name = "cd_lq",
      scode = "vector[cd_W] cd_lq;", pll_args = "data vector cd_lq"
    ))
  }
  rows <- which(data$n == 0)
  rows <- rows[order(data$root_day[rows])]
  # The smooth terms and their blocks, as brms numbers them.
  f <- stats::update(formula$pforms$lroot, .cd_y ~ .)
  gdata <- data.frame(root_day = data$root_day[rows], .cd_y = 0)
  gsdata <- brms::make_standata(f, gdata)
  blocks <- sub(
    "^Zs_", "", grep("^Zs_[0-9]+_[0-9]+$", names(gsdata), value = TRUE)
  )
  # `Ks` is zero when brms builds no unpenalised basis, as with degree-zero
  # P-splines, so there is no `Xs_lroot` or `bs_lroot`.
  lin <- if (isTRUE(gsdata$Ks > 0)) "Xs_lroot[cd_grid] * bs_lroot"
  lp <- paste(
    c(lin, sprintf("Zs_lroot_%s[cd_grid] * s_lroot_%s", blocks, blocks)),
    collapse = " + "
  )
  return(sv +
    .cd_int_array_stanvar(as.array(rows), "cd_grid", "cd_W") +
    brms::stanvar(
      block = "tparameters", position = "end",
      scode = sprintf("  vector[cd_W] cd_lq = log_softmax(%s);", lp),
      pll_args = "vector cd_lq"
    ))
}

#' An integer array `stanvar` that `reduce_sum` threading can pass on
#'
#' brms guesses the type of a stanvar passed to `partial_log_lik_lpmf` from
#' its data, so gives multi-dimensional arrays and arrays of length one the
#' wrong type. The type is given here.
#' @param x The data.
#' @param name The Stan name.
#' @param dims The Stan dimensions, for example `"cd_G, cd_E"`.
#' @return A `stanvars` object.
#' @keywords internal
.cd_int_array_stanvar <- function(x, name, dims) {
  commas <- strrep(",", nchar(gsub("[^,]", "", dims)))
  # rstan reads a vector of length one as a scalar unless it has a dim.
  if (is.null(dim(x))) {
    x <- as.array(x)
  }
  return(brms::stanvar(
    x = x, name = name,
    scode = sprintf("array[%s] int %s;", dims, name),
    pll_args = sprintf("data array[%s] int %s", commas, name)
  ))
}

#' The `primarycensored` Stan functions
#'
#' Loaded as Stan code (`cpp = FALSE`), so the model needs no C++ header and
#' compiles with either `brms` backend.
#' @return Stan code as a string.
#' @keywords internal
.cd_pcd_stan_functions <- function() {
  return(primarycensored::pcd_load_stan_functions(cpp = FALSE))
}

#' The generic `chronodist` Stan functions
#'
#' Prefixed by [.cd_stan_sentinels()], which the Stan files call. The
#' functions that share messages across rows of a pattern are in their own
#' file.
#' @return Stan code as a string.
#' @keywords internal
.cd_stan_functions <- function() {
  return(paste(
    c(
      .cd_stan_sentinels(), .cd_stan_chunk("chronodist_functions.stan"),
      .cd_stan_chunk("chronodist_shared.stan")
    ),
    collapse = "\n"
  ))
}

#' Read a Stan chunk of the package
#'
#' As epidist's `.stan_chunk()`, for the files in `inst/stan`.
#' @param path Path of the file within `inst/stan`.
#' @return Stan code as a string.
#' @keywords internal
.cd_stan_chunk <- function(path) {
  local_path <- system.file("stan", path, package = "chronodist")
  return(paste(readLines(local_path), collapse = "\n"))
}

#' Label the Stan code with the `chronodist` version
#'
#' As epidist's `.version_stanvar()`.
#' @return A `stanvars` object with a comment in the functions block.
#' @keywords internal
.cd_version_stanvar <- function() {
  return(brms::stanvar(
    block = "functions",
    scode = paste0(
      "// code chunks used from chronodist ",
      utils::packageVersion("chronodist"), "\n"
    )
  ))
}

#' Stan functions returning the sentinel values
#'
#' The sentinels are defined once, in R, as `.cd_inf_time` and
#' `.cd_missing_date`.
#' @return Stan code as a character vector.
#' @keywords internal
.cd_stan_sentinels <- function() {
  return(c(
    "/**",
    "  * Observation time that stands for none",
    "  * @ingroup chronodist",
    "  */",
    sprintf("int chronodist_inf_time() {\n  return %d;\n}", .cd_inf_time),
    "/**",
    "  * Value of a missing recorded date",
    "  * @ingroup chronodist",
    "  */",
    sprintf(
      "int chronodist_missing_date() {\n  return %d;\n}", .cd_missing_date
    )
  ))
}

#' Stratum representative rows
#' @param data An `epidist_chronodist_model` after
#'   [epidist::epidist_transform_data_model()].
#' @return The first row of each stratum.
#' @keywords internal
.cd_srow <- function(data) {
  return(as.integer(attr(data, "cd_srow")))
}

#' Rows, pathways and delay pmfs of each stratum
#'
#' Rows are sorted by stratum, so the rows of a stratum that hold
#' individuals are a block. The root window rows, which hold none, are left
#' out.
#' @param data An `epidist_chronodist_model` after
#'   [epidist::epidist_transform_data_model()].
#' @return A list with `range`, a matrix of each stratum's first and last
#'   row (`1` and `0` for a stratum with no such rows), `paths`, a strata
#'   by pathways matrix with `1` for each pathway with a row in the stratum,
#'   and `pmf`, a strata by delays matrix numbering the distinct pmfs of
#'   each delay. Strata with the same number share that delay's pmf.
#' @keywords internal
.cd_strata <- function(data) {
  n_s <- length(.cd_srow(data))
  n_g <- nrow(attr(data, "structure")$active)
  rng <- matrix(c(1L, 0L), n_s, 2, byrow = TRUE)
  paths <- matrix(0L, n_s, n_g)
  for (s in seq_len(n_s)) {
    i <- which(data$cd_stratum == s & data$n > 0)
    if (length(i) == 0) next
    if (any(diff(i) != 1L)) {
      cli::cli_abort("The rows of a stratum must be contiguous.")
    }
    rng[s, ] <- c(min(i), max(i))
    paths[s, unique(data$cd_pathway[i])] <- 1L
  }
  return(list(range = rng, paths = paths, pmf = attr(data, "cd_spmf")))
}

#' The `chronodist` lpmf for a given data set
#'
#' The lpmf is the Stan chunk `inst/stan/chronodist_lpmf.stan`, read with
#' [.cd_stan_chunk()] and its placeholders filled in for the model, as
#' epidist does for its model chunks. Its body, `chronodist_lpmf_impl()`,
#' is fixed. Each delay's daily pmf and CDF are built with
#' `primarycensored` once per stratum of rows sharing their distributional
#' parameters, along with the pmf and CDF of each pair of delays in sequence
#' that the closed form needs. So is the log probability of being in the
#' line list for each pathway, `chronodist_cond_lnorm()`, which does not
#' depend on a row's dates or observation time. Every row's recorded dates
#' are passed to `chronodist_closed_ll()` where its pathway allows, and to
#' the grid likelihood `chronodist_ll()` otherwise, less that log
#' probability, and weighted by how many individuals share them. What the
#' closed form needs from each row's dates is built once in R
#' ([.cd_row_index()]), so each row only looks it up.
#'
#' The placeholders are:
#' - `cd_delay_pmf_cases`, one case per delay in
#'   `chronodist_delay_pmf_k()`, with its `primarycensored` parameters;
#' - `cd_dpar_cases`, one case per distributional parameter in
#'   `chronodist_dpar()`;
#' - `cd_dpars_decl` and `cd_dpars_pack`, the distributional parameters as
#'   arguments and as the values passed on. They are passed as `brms`
#'   passes them rather than packed into one array, which would copy them
#'   on every call;
#' - `cd_dates_decl` and `cd_dates_pack`, likewise for the recorded dates;
#' - `cd_lq_decl` and `cd_lq_pass`, the root curve argument and the curve
#'   passed on, a vector of one 0 without a curve;
#' - `cd_root_prior_id`, the root prior: 0 flat, 1 growth, 2 a curve;
#' - `cd_perror_dp`, `cd_pmiss_dp` and `cd_pgrowth_dp`, the index of
#'   `perror`, `pmiss` and `pgrowth` among the distributional parameters, 0
#'   without growth;
#' - `cd_perror_off` and `cd_pmiss_off`, the index of each event's offset to
#'   `perror` and `pmiss`, 0 for an offset fixed at 0. Such an offset is
#'   never read, so the default model costs what a shared one does;
#' - `cd_error_kind`, `cd_error_size_dp`, `cd_error_theta_dp` and
#'   `cd_error_reach`: each error family (1 uniform, 2 Laplace, 3 normal),
#'   the index of its kernel parameter and mixing weight (0 for none), and
#'   the reach of the kernels.
#'
#' A parameter the formula fixes is passed by `brms` as one value, so it is
#' declared `real` and read without a row index.
#'
#' With `options(chronodist.profile = TRUE)` each stage keeps its Stan
#' `profile()` statement, so its time shows in `cmdstanr`'s `$profiles()`.
#' Otherwise each is a plain block.
#' @param data An `epidist_chronodist_model`.
#' @param profile Whether to keep the Stan `profile()` statements.
#' @return Stan code as a string.
#' @keywords internal
.cd_stan_lpmf <- function(data,
                          profile = getOption("chronodist.profile", FALSE)) {
  spec <- .cd_dpar_spec(data)
  n_e <- length(attr(data, "structure")$events)
  root_prior <- .cd_root_prior_id(attr(data, "primary"))
  dates <- paste0("d", seq_len(n_e))
  dp_index <- function(dpar) {
    return(match(dpar, spec$dpars))
  }
  fixed <- .cd_fixed(data)
  off_index <- function(dpars) {
    zero <- vapply(fixed[dpars], .cd_is_zero, logical(1))
    return(toString(ifelse(zero, 0L, dp_index(dpars))))
  }
  is_fixed <- spec$dpars %in% names(fixed)
  subs <- c(
    cd_delay_pmf_cases = .cd_delay_pmf_cases(data, spec),
    cd_dpar_cases = .cd_stan_cases("j", .cd_dpar_ref(spec$dpars, data)),
    cd_dpars_decl = toString(
      paste(ifelse(is_fixed, "real", "vector"), spec$dpars)
    ),
    cd_dpars_pack = toString(spec$dpars),
    cd_dates_decl = toString(paste("array[] int", dates)),
    cd_dates_pack = toString(dates),
    cd_lq_decl = if (root_prior == 2L) ", vector lq" else "",
    cd_lq_pass = if (root_prior == 2L) "lq" else "rep_vector(0, 1)",
    cd_root_prior_id = as.character(root_prior),
    cd_perror_dp = as.character(dp_index("perror")),
    cd_pmiss_dp = as.character(dp_index("pmiss")),
    cd_perror_off = off_index(spec$offsets$perror),
    cd_pmiss_off = off_index(spec$offsets$pmiss),
    cd_error_kind = toString(match(.cd_error(data), .cd_error_kinds())),
    cd_error_size_dp = toString(.cd_or_zero(dp_index(spec$error$size))),
    cd_error_theta_dp = toString(.cd_or_zero(dp_index(spec$error$theta))),
    cd_error_reach = as.character(.cd_error_reach_of(data)),
    cd_pgrowth_dp = as.character(
      if (root_prior == 1L) dp_index("pgrowth") else 0L
    )
  )
  code <- .cd_stan_chunk("chronodist_lpmf.stan")
  for (placeholder in names(subs)) {
    code <- gsub(placeholder, subs[[placeholder]], code, fixed = TRUE)
  }
  if (!isTRUE(profile)) {
    code <- gsub("profile\\(\"[a-z_]+\"\\) ", "", code)
  }
  return(code)
}

#' Distributional parameters on row `i` in Stan
#'
#' A parameter the formula fixes is one value rather than a vector.
#' @param dpars Parameter names.
#' @param data An `epidist_chronodist_model`. Its fixed parameters are
#'   those of [.cd_fixed()].
#' @return Stan expressions, one per parameter.
#' @keywords internal
.cd_dpar_ref <- function(dpars, data) {
  fixed <- dpars %in% names(.cd_fixed(data))
  return(ifelse(fixed, dpars, paste0(dpars, "[i]")))
}

#' The root prior's code in the Stan functions
#' @param primary The `primary` of the model data.
#' @return `0` for flat, `1` for exponential growth and `2` for a root
#'   curve.
#' @keywords internal
.cd_root_prior_id <- function(primary) {
  if (identical(primary, "curve")) {
    return(2L)
  }
  return(as.integer(identical(primary, "expgrowth")))
}

#' One case per delay of `chronodist_delay_pmf_k()`
#'
#' Each delay's `primarycensored` parameters, which may be a different
#' parameterisation from the family's own Stan density, as for the Stacy
#' form of gengamma, written in terms of the model's distributional
#' parameters on row `i`.
#' @param data An `epidist_chronodist_model`.
#' @param spec The model's parameters from [.cd_dpar_spec()].
#' @return Stan code as a string.
#' @keywords internal
.cd_delay_pmf_cases <- function(data, spec) {
  delays <- attr(data, "delays")
  primary <- epidist::epidist_primary_stancode(
    .cd_primary_name(data),
    index = "i"
  )
  pmfs <- vapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    native <- fam$pcd_param
    if (is.null(native)) native <- fam$param
    refs <- .cd_dpar_ref(spec$delay[[k]], data)
    for (i in seq_along(fam$dpars)) {
      native <- gsub(paste0("\\b", fam$dpars[i], "\\b"), refs[i], native)
    }
    return(sprintf(
      "chronodist_delay_pmf(D, %d, {%s}, %s)", fam$pcd_id, native, primary
    ))
  }, character(1))
  return(.cd_stan_cases("k", pmfs))
}

#' Stan code returning one of several values by an index
#'
#' @param index Name of the index.
#' @param values Stan expressions, one for each value of the index from 1.
#' @return Stan code as a string: one `if` per value but the last, which is
#'   returned otherwise.
#' @keywords internal
.cd_stan_cases <- function(index, values) {
  n <- length(values)
  cases <- sprintf(
    "  if (%s == %d) {\n    return %s;\n  }", index, seq_len(n), values
  )
  cases[n] <- sprintf("  return %s;", values[n])
  return(paste(cases, collapse = "\n"))
}

#' Rows that hold the days of the root window
#'
#' One row per day of the root window, with `root_day` from `0` and a
#' weight `n` of zero, so they add nothing to the likelihood. `brms` builds
#' the basis of the smooth root curve `lroot` on these rows. Every other
#' column is copied from the first row, so the rows fall in its stratum and
#' pathway.
#' @param data Rows of an `epidist_chronodist_model`.
#' @param W Number of days in the root window.
#' @return A data frame with `W` rows and the columns of `data`.
#' @keywords internal
.cd_window_rows <- function(data, W) {
  out <- data[rep(1L, W), , drop = FALSE]
  out$root_day <- seq_len(W) - 1L
  out$n <- 0
  rownames(out) <- NULL
  return(out)
}
