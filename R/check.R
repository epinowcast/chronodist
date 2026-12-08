#' Check a fit for a chain that treats every date as wrong
#'
#' The likelihood has a second mode in which every recorded date is wrong.
#' A chain that lands there has an error probability, `perror`, near 1,
#' the root curve collapses and the delays come out short.
#' The default starting values make this rare but a user's own `init`,
#' a wider prior or a different data set can still reach it.
#'
#' For the shared `perror` and for each event, the check takes the
#' probability `inv_logit(perror + perror<event>)` from the intercepts
#' and averages it over the draws of each chain.
#' It warns when some chains average above `threshold` and others do not.
#' Chains that all agree are left to the usual convergence checks.
#' Covariates in the `perror` formula are not used, so a chain is judged at
#' the reference level.
#' [chronodist_prob_draws()] runs this check.
#'
#' @param object A fit from [epidist::epidist()] with an
#'   `epidist_chronodist_model`.
#' @param threshold Mean error probability above which a chain is flagged.
#' @return A `tibble` with one row per parameter and chain, with columns
#'   `parameter` (`"perror"` or the event's name), `.chain`, `perror` (the
#'   chain's mean probability) and `flagged`. It is returned invisibly.
#' @family postprocess
#' @examples
#' \dontrun{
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
#' chronodist_check_fit(fit)
#' }
#' @export
chronodist_check_fit <- function(object, threshold = 0.9) {
  means <- .cd_perror_chain_means(.cd_perror_draws(object))
  means$flagged <- means$perror > threshold
  # Chains that all agree are a convergence matter, not a wrong mode.
  mixed <- vapply(
    split(means$flagged, means$parameter),
    function(x) any(x) && !all(x),
    logical(1)
  )
  bad <- means[means$flagged & means$parameter %in% names(mixed)[mixed], ]
  if (nrow(bad) > 0) {
    chains <- unique(bad$.chain)
    pars <- unique(bad$parameter)
    cli_warn(c(
      "Error probability above {threshold} for {.val {pars}} in
      {cli::qty(length(chains))}chain{?s} {chains}, but not in the others.",
      i = "Every recorded date is treated as wrong in this mode.
      Refit with a different {.arg seed} or {.arg init}."
    ))
  }
  return(invisible(means))
}

#' Draws of the intercepts of `perror` and its per-event offsets
#' @inheritParams chronodist_check_fit
#' @return A `draws_df` with the `.chain` column.
#' @keywords internal
.cd_perror_draws <- function(object) {
  return(brms::as_draws_df(
    object,
    variable = "^b_perror[a-z]*_Intercept$", regex = TRUE
  ))
}

#' Mean error probability of each chain for the shared value and each event
#' @param draws Output of [.cd_perror_draws()].
#' @return A `tibble` with `parameter`, `.chain` and `perror`.
#' @keywords internal
.cd_perror_chain_means <- function(draws) {
  draws <- as.data.frame(draws)
  vars <- grep("^b_perror[a-z]*_Intercept$", names(draws), value = TRUE)
  if (!"b_perror_Intercept" %in% vars || nrow(draws) == 0) {
    return(tibble::tibble(
      parameter = character(), .chain = integer(), perror = numeric()
    ))
  }
  events <- sub("^b_perror(.*)_Intercept$", "\\1", vars)
  events <- events[nzchar(events)]
  event_offset <- function(e) {
    if (!nzchar(e)) {
      return(0)
    }
    return(draws[[paste0("b_perror", e, "_Intercept")]])
  }
  out <- lapply(c("perror", events), function(p) {
    e <- if (p == "perror") "" else p
    prob <- stats::plogis(draws$b_perror_Intercept + event_offset(e))
    means <- tapply(prob, draws$.chain, mean)
    return(tibble::tibble(
      parameter = p, .chain = as.integer(names(means)),
      perror = as.numeric(means)
    ))
  })
  return(do.call(rbind, out))
}
