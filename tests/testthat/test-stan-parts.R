skip_if_no_cmdstan()

# Each part of the Stan likelihood on its own, against the R reference, so
# no test needs the full lpmf to check one part.

# The toy model, with an error family and the per-event offsets in `free`
# freed.
parts_data <- function(error = "uniform", free = character(0)) {
  out <- as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  )
  attr(out, "error") <- error
  attr(out, "error_reach") <- .edt_error_reach(error)
  fixed <- .edt_fixed(out)
  attr(out, "edt_fixed") <- fixed[setdiff(names(fixed), free)]
  return(out)
}

# The distributional parameters as the Stan functions take them, in the
# model's order: a vector over rows each, or one value if fixed.
stan_dpars <- function(data, dpars) {
  out <- lapply(dpars, rep_len, length.out = nrow(data))
  fixed <- .edt_fixed(data)
  out[setdiff(names(fixed), names(dpars))] <- fixed[
    setdiff(names(fixed), names(dpars))
  ]
  return(out[.edt_dpar_spec(data)$dpars])
}

test_that("epidisttree_event_prob() moves each event by its own offset", {
  offsets <- .edt_offset_dpars(attr(parts_data(), "structure")$events)$perror
  data <- parts_data(free = offsets[2])
  spec <- .edt_dpar_spec(data)
  fns <- compile_edt_functions(data)
  dp <- toy_dpars(n = 1)
  dp[[offsets[2]]] <- -1.5
  prep <- mock_prep(data, dp)
  off <- ifelse(offsets == offsets[2], match(offsets, spec$dpars), 0L)
  for (i in seq_len(nrow(data))) {
    stan <- do.call(fns$epidisttree_event_prob, c(
      list(j = match("perror", spec$dpars), off = off, i = i),
      stan_dpars(data, dp)
    ))
    want <- rep_len(.edt_event_prob(prep, "perror", offsets, i), length(off))
    expect_equal(as.numeric(stan), as.numeric(want), tolerance = 1e-10)
  }
  expect_false(isTRUE(all.equal(stan[1], stan[2])))
})

test_that("epidisttree_delay_pmf_k() builds each delay pmf as R does", {
  data <- parts_data()
  spec <- .edt_dpar_spec(data)
  fns <- compile_edt_functions(data)
  dp <- toy_dpars(n = 1)
  delays <- attr(data, "delays")
  D <- max(attr(data, "max_delay"))
  for (k in seq_len(nrow(delays))) {
    stan <- do.call(fns$epidisttree_delay_pmf_k, c(
      list(k = k, i = 1L),
      stan_dpars(data, dp),
      list(D = D, primary_params = numeric(0))
    ))
    want <- .edt_pmf(delays$family[[k]], dp[spec$delay[[k]]], D)
    expect_equal(as.numeric(stan), as.numeric(want), tolerance = 1e-8)
  }
})

test_that("epidisttree_delay_pmf_k() passes gengamma parameters as R does", {
  skip_if_not_installed("flexsurv")
  delays <- with_families(epidisttree_delays("onset", "report"), "gengamma")
  D <- 8L
  data <- as_epidist_tree_model(
    data.frame(onset = as.Date("2025-01-01"), report = as.Date("2025-01-03")),
    delays,
    obs_date = as.Date("2025-01-03"), max_delay = D, primary = "uniform"
  )
  fns <- compile_edt_functions(data)
  dp <- list(1, 0.5, 0.7, 0.1, 0.2)
  names(dp) <- .edt_dpar_spec(data)$dpars[seq_along(dp)]
  stan <- do.call(fns$epidisttree_delay_pmf_k, c(
    list(k = 1L, i = 1L), stan_dpars(data, dp),
    list(D = D, primary_params = numeric(0))
  ))
  want <- .edt_pmf("gengamma", dp[1:3], D)
  expect_equal(as.numeric(stan), as.numeric(want), tolerance = 1e-8)
})

test_that("epidisttree_paths_delays() marks the delays of used pathways", {
  data <- parts_data()
  st <- attr(data, "structure")
  fns <- compile_edt_functions(data)
  K <- nrow(attr(data, "delays"))
  for (h in seq_len(nrow(st$active))) {
    gused <- as.integer(seq_len(nrow(st$active)) == h)
    out <- fns$epidisttree_paths_delays(
      gused, rows(st$active), rows(st$pdelay), K
    )
    want <- as.integer(seq_len(K) %in% st$pdelay[h, st$active[h, ] > 0])
    expect_identical(as.integer(out), want, label = paste("pathway", h))
  }
})

test_that("epidisttree_pair_pmf() convolves two delays", {
  fns <- compile_edt_functions(parts_data())
  p1 <- c(0.2, 0.5, 0.3)
  p2 <- c(0.6, 0.1, 0.2, 0.1)
  out <- fns$epidisttree_pair_pmf(p1, p2, 8L)
  conv <- vapply(0:7, function(t) {
    i <- 0:t
    return(sum(c(p1, 0 * p2)[i + 1] * c(p2, 0 * p1)[t - i + 1], na.rm = TRUE))
  }, numeric(1))
  expect_equal(as.numeric(out[[1]]), conv, tolerance = 1e-12)
  expect_equal(as.numeric(out[[2]]), cumsum(conv), tolerance = 1e-12)
})

test_that("the error family weights match R", {
  data <- parts_data(c("uniform", "laplace", "normal"))
  fns <- compile_edt_functions(data)
  kind <- match(.edt_error(data), .edt_error_kinds())
  eta <- c(0, 0.4, -0.7)
  theta <- as.numeric(.edt_softmax_theta(matrix(eta[-1], 1)))
  expect_equal(fns$epidisttree_error_pu(eta, kind), theta[1], tolerance = 1e-12)
  expect_equal(
    as.numeric(fns$epidisttree_error_kth(eta, kind)), theta[2:3],
    tolerance = 1e-12
  )
  kw <- 9L
  kwt <- fns$epidisttree_error_kwt(kind, c(0, 2.5, 1.5), kw)
  pars <- list(errorscale = 2.5, errorsd = 1.5)
  want <- cbind(
    exp(.edt_kernel_lw(pars, "laplace", 1)(seq_len(kw))[1, ]),
    exp(.edt_kernel_lw(pars, "normal", 1)(seq_len(kw))[1, ])
  )
  expect_equal(unname(kwt), want, tolerance = 1e-12)
})

test_that("epidisttree_path_mix() matches the R pathway mixture", {
  fns <- compile_edt_functions(parts_data())
  # Three pathways from onset: reported only, reported and dead, and
  # reported and hospitalised.
  delays <- with_families(epidisttree_delays(
    from = c("onset", "onset", "onset"), to = c("report", "death", "hosp"),
    pathway = list(c("reported", "died", "admitted"), "died", "admitted"),
    name = c("r", "d", "h")
  ))
  st <- .edt_delay_structure(delays)
  D <- 6L
  pars <- list(
    pmf = lapply(1:3, function(k) .edt_pmf("lognormal", list(0.8, 0.5), D)),
    perror = 0.1, pmiss = 0.2
  )
  n_g <- nrow(st$active)
  lpp <- log(seq_len(n_g) / sum(seq_len(n_g)))
  ev <- c("onset", "report", "death", "hosp")
  dates <- c(0L, 2L, NA, NA)[match(st$events, ev)]
  tobs <- 12L
  set <- c(1L, 3L)
  lpc <- vapply(seq_len(n_g), function(k) {
    up <- .edt_upward(dates, k, tobs, 0L, 1L, pars, st, D)
    return(up$loglik + up$lnorm)
  }, numeric(1))
  lnc <- vapply(seq_len(n_g), function(k) {
    return(.edt_cond_lnorm(pars, k, 0L, st, D, 1L, tobs))
  }, numeric(1))
  stan <- fns$epidisttree_path_mix(
    lpp, seq_len(n_g), as.integer(seq_len(n_g) %in% set), lpc, lnc
  )
  want <- .edt_mix_loglik(
    dates, set, lpp, tobs, 0L, 1L, rep(list(pars), n_g), st, D
  )
  expect_equal(stan, as.numeric(want), tolerance = 1e-8)
})
