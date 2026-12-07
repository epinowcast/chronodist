# A minimal `brmsprep` for a `chronodist` data set, so the family's
# `log_lik` and `posterior_predict` can be called without a fit. `dpars` is a
# named list of parameter values, each a vector over draws shared by every
# row. Parameters the model fixes (see .cd_fixed()) that are not given keep
# their fixed value, as `brms` keeps them.
mock_prep <- function(data, dpars) {
  cd_family <- delays_family(attr(data, "delays"))
  cd_family$error <- .cd_error(data)
  fam <- epidist_family_model.epidist_chronodist_model(data, cd_family)
  ndraws <- length(dpars[[1]])
  n_row <- nrow(data)
  cols <- .cd_vint_cols(attr(data, "structure"))
  pdata <- list(Y = data$y, vreal1 = data$n)
  for (j in seq_along(cols)) {
    pdata[[paste0("vint", j)]] <- data[[cols[j]]]
  }
  # Each row's possible pathways, as the Stan data hold them.
  comp <- .cd_components(data)
  pdata$cd_cmp <- comp$cmp
  pdata$cd_crow <- cbind(0L, 0L, comp$data$cd_pathway)
  fixed <- .cd_fixed(data)
  fixed <- fixed[setdiff(names(fixed), names(dpars))]
  return(structure(
    list(
      dpars = c(lapply(dpars, matrix, nrow = ndraws, ncol = n_row), fixed),
      ndraws = ndraws, nobs = n_row, data = pdata, family = fam
    ),
    class = "brmsprep"
  ))
}

toy_linelist <- function() {
  return(data.frame(
    onset = as.Date(c("2025-01-01", NA, "2025-01-03")),
    report = as.Date(c("2025-01-03", "2025-01-04", "2025-01-04")),
    hosp = as.Date(c("2025-01-04", "2025-01-02", NA)),
    death = as.Date(c("2025-01-07", "2025-01-06", NA))
  ))
}

toy_dpars <- function(n = 2) {
  out <- list(
    mu = rep(0.8, n), sigma = rep(0.5, n),
    muoh = rep(2, n), shapeoh = rep(2, n),
    muhd = rep(2.5, n), shapehd = rep(1.5, n),
    perror = seq(0.05, 0.2, length.out = n)
  )
  out$pmiss <- seq(0.1, 0.3, length.out = n)
  return(out)
}

# Give each delay its family, as `epidist()` does from its `family`
# argument, so internal helpers can be called without a fit.
with_families <- function(delays, family = brms::lognormal()) {
  return(.cd_set_families(delays, .cd_delay_families(family, delays)))
}

# The `epidist()` family that gives every delay its family in `delays`.
delays_family <- function(delays) {
  if (is.null(delays$dist)) {
    return(brms::lognormal())
  }
  overrides <- stats::setNames(as.list(delays$dist[-1]), delays$name[-1])
  return(do.call(chronodist_family, c(list(delays$dist[1]), overrides)))
}

# The draw index of `n` draws from `nchains` chains of equal length, as
# `epidist::epidist_draw_index()` gives for every draw of a fit.
toy_index <- function(n, nchains = 1) {
  draws <- seq_len(n)
  niter <- as.integer(n %/% nchains)
  return(data.frame(
    .chain = (draws - 1L) %/% niter + 1L,
    .iteration = (draws - 1L) %% niter + 1L,
    .draw = draws
  ))
}
