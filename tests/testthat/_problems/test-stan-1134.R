# Extracted from test-stan.R:1134

# prequel ----------------------------------------------------------------------
skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)
stan_cache <- new.env()
stan_fns <- function(data) {
  if (is.null(stan_cache$fns)) {
    code <- paste(
      "functions {",
      .cd_pcd_stan_functions(),
      .cd_stan_functions(),
      .cd_stan_lpmf(data),
      "}",
      sep = "\n"
    )
    f <- cmdstanr::write_stan_file(code)
    mod <- cmdstanr::cmdstan_model(f,
      force_recompile = FALSE,
      compile_standalone = TRUE
    )
    stan_cache$fns <- mod$functions
  }
  return(stan_cache$fns)
}
stan_ll <- function(fns, dates, g, tobs, tref, win, pmf, ...) {
  return(fns$chronodist_ll(
    dates, g, tobs, tref, win, pmf, lapply(pmf, cumsum), ...
  ))
}
rows <- function(m) {
  return(lapply(seq_len(nrow(m)), function(i) {
    return(m[i, ])
  }))
}
tab_arg <- function(st, n_k, what, real_time = TRUE) {
  return(rows(.cd_tables(st, n_k, real_time)[[what]]))
}
slabs <- function(a) {
  return(lapply(seq_len(dim(a)[1]), function(i) {
    return(rows(matrix(a[i, , ], dim(a)[2])))
  }))
}
stan_index <- function(ix) {
  return(list(
    rows(ix$cfcol), rows(ix$root), slabs(ix$basis), slabs(ix$offset)
  ))
}
idx_args <- function(dates, g, tobs, st, D, n_k, real_time = TRUE) {
  kids <- .cd_kids(st)
  return(c(
    stan_index(.cd_row_index(dates, g, tobs, st, D, real_time, n_k)),
    list(rows(kids$kids), rows(kids$below))
  ))
}
data_strata_args <- function(data) {
  s <- .cd_strata(data)
  return(list(rows(s$range), rows(s$paths)))
}
one_stratum <- function(n, n_g) {
  return(list(list(c(1L, n)), list(rep(1L, n_g))))
}
data_idx_args <- function(data) {
  kids <- .cd_kids(attr(data, "structure"))
  return(c(
    stan_index(.cd_data_index(data)),
    list(rows(kids$kids), rows(kids$below))
  ))
}
ebola_delays <- function() {
  hosp <- c("hospitalised-alive", "hospitalised-dead")
  return(chronodist_delays(
    from = c("onset", "onset", "hospitalisation", "onset"),
    to = c(
      "case_report", "hospitalisation", "outcome_report", "outcome_report"
    ),
    pathway = list(
      c("community-alive", "community-dead", hosp), hosp, hosp,
      "community-dead"
    ),
    family = "gamma",
    name = c("report", "hosp", "outcome", "death")
  ))
}
tail_pars <- list(
  c(1.34, 5.92), c(0.391, 0.303), c(0.48, 1.08), c(2.11, 2.94),
  c(0.36, 0.201), c(7, 2)
)
ebola_fns <- function() {
  if (is.null(stan_cache$ebola)) {
    ll <- data.frame(
      stringsAsFactors = FALSE,
      pathway = "community-alive", onset = as.Date("2025-01-01"),
      case_report = as.Date("2025-01-03"), hospitalisation = as.Date(NA),
      outcome_report = as.Date(NA)
    )
    one <- as_epidist_chronodist_model(
      ll, ebola_delays(),
      pathway = "pathway", obs_time = as.Date("2025-01-03"), max_delay = 60,
      primary = "uniform"
    )
    code <- paste(
      "functions {",
      .cd_pcd_stan_functions(),
      .cd_stan_functions(),
      .cd_stan_lpmf(one),
      "}",
      sep = "\n"
    )
    mod <- cmdstanr::cmdstan_model(
      cmdstanr::write_stan_file(code),
      compile_standalone = TRUE
    )
    stan_cache$ebola <- mod$functions
  }
  return(stan_cache$ebola)
}
strata_linelist <- function() {
  d <- function(x) {
    return(as.Date("2014-08-01") + x)
  }
  return(data.frame(
    stringsAsFactors = FALSE,
    pathway = c(
      "hospitalised-dead", "community-alive", "hospitalised-dead",
      "community-dead", "community-alive"
    ),
    onset = d(c(0, 0, 3, 1, NA)),
    case_report = d(c(2, 4, NA, 5, 7)),
    hospitalisation = d(c(3, NA, 6, NA, NA)),
    outcome_report = d(c(11, NA, 20, 9, NA))
  ))
}
ebola_growth_fns <- function() {
  if (is.null(stan_cache$ebola_growth)) {
    one <- as_epidist_chronodist_model(
      strata_linelist()[2, ], ebola_delays(),
      pathway = "pathway", obs_time = as.Date("2014-08-20"), max_delay = 60,
      primary = "expgrowth"
    )
    code <- paste(
      "functions {",
      .cd_pcd_stan_functions(),
      .cd_stan_functions(),
      .cd_stan_lpmf(one),
      "}",
      sep = "\n"
    )
    mod <- cmdstanr::cmdstan_model(
      cmdstanr::write_stan_file(code),
      compile_standalone = TRUE
    )
    stan_cache$ebola_growth <- mod$functions
  }
  return(stan_cache$ebola_growth)
}
strata_lpmf <- function(fns, cd_data, stratum, w, mu, shape, perror, pmiss,
                        pgrowth = NULL, entry = 0L, poison = FALSE,
                        stan_pmf = FALSE, slices = NULL) {
  st <- attr(cd_data, "structure")
  nerr <- attr(cd_data, "n_err_days")
  max_d <- attr(cd_data, "max_delay")
  dcols <- paste0("cd_d", seq_along(st$events))
  expected <- sum(vapply(seq_len(nrow(cd_data)), function(i) {
    s <- stratum[i]
    pars <- list(
      pmf = lapply(1:4, function(k) {
        if (stan_pmf) {
          return(matrix(stan_gamma_pmf(
            fns, mu[s, k], shape[s, k], max_d,
            if (is.null(pgrowth)) NULL else pgrowth[s]
          ), 1))
        }
        return(.cd_pmf(
          "gamma", list(mu[s, k], shape[s, k]), max_d,
          pgrowth = if (is.null(pgrowth)) NULL else pgrowth[s]
        ))
      }),
      perror = perror[s], pmiss = pmiss[s],
      pgrowth = if (is.null(pgrowth)) NULL else pgrowth[s]
    )
    dates <- as.integer(unlist(cd_data[i, dcols]))
    dates[dates == -100000L] <- NA
    up <- .cd_upward(
      dates, cd_data$cd_pathway[i], cd_data$cd_tobs[i], cd_data$cd_tref[i],
      cd_data$cd_win[i], pars, st, max_d, nerr,
      entry = entry
    )
    return(w[i] * up$loglik)
  }, numeric(1)))
  if (poison) {
    for (s in unique(stratum)) {
      g <- unique(cd_data$cd_pathway[stratum == s])
      used <- unique(st$pdelay[g, ][st$pdelay[g, ] > 0])
      unused <- setdiff(1:4, used)
      mu[s, unused] <- 1e6
      shape[s, unused] <- 0
    }
  }
  by_row <- function(x) {
    return(x[stratum])
  }
  row_args <- list(cd_data$y)
  for (k in 1:4) {
    row_args <- c(row_args, list(by_row(mu[, k]), by_row(shape[, k])))
  }
  row_args <- c(
    row_args, list(by_row(perror), by_row(pmiss)),
    if (!is.null(pgrowth)) list(by_row(pgrowth)),
    list(cd_data$cd_pathway, cd_data$cd_tobs, cd_data$cd_tref, cd_data$cd_win),
    lapply(dcols, function(x) cd_data[[x]]),
    list(stratum, w)
  )
  sdata <- cd_data
  sdata$cd_stratum <- stratum
  attr(sdata, "cd_srow") <- match(sort(unique(stratum)), stratum)
  ss <- data_strata_args(sdata)
  # Data the lpmf takes whole, as brms passes it with and without threading.
  data_args <- c(
    list(
      rows(st$active), rows(st$parent), rows(st$pdelay),
      rows(st$order), st$depth, ss[[1]], ss[[2]], max_d,
      log(nerr), entry,
      rows(.cd_pairs(st)$pairs), rows(.cd_pairs(st)$index),
      .cd_pairs(st)$closed,
      tab_arg(st, 4L, "lags"), tab_arg(st, 4L, "tails"),
      tab_arg(st, 4L, "lagid"), tab_arg(st, 4L, "tailid")
    ),
    data_idx_args(cd_data)
  )
  # The rows `i` alone, as a `reduce_sum` slice starting at row `min(i)`.
  slice_lpmf <- function(i) {
    return(do.call(fns$chronodist_lpmf, c(
      lapply(row_args, `[`, i), data_args, list(min(i), numeric(0))
    )))
  }
  if (is.null(slices)) slices <- list(seq_len(nrow(cd_data)))
  lp <- sum(vapply(slices, slice_lpmf, numeric(1)))
  return(c(lp = lp, expected = expected))
}
stan_gamma_pmf <- function(fns, mu, shape, D, pgrowth = NULL) {
  growth <- !is.null(pgrowth)
  return(fns$chronodist_delay_pmf(
    D, primarycensored::pcd_stan_dist_id("gamma"), c(shape, shape / mu),
    if (growth) 2L else 1L, if (growth) pgrowth else numeric(0)
  ))
}
strata_pars <- function() {
  return(list(
    stratum = c(1L, 1L, 2L, 2L, 3L), w = c(1, 2, 1, 3, 1),
    mu = rbind(c(1.2, 1.5, 2.1, 2.4), c(1.4, 1.6, 2, 2.2), c(1.1, 1.7, 2.3, 2)),
    shape = rbind(c(3, 2, 2.5, 4), c(5, 1.5, 2, 3), c(2, 3, 1.5, 6)),
    perror = c(0.05, 0.1, 0.2), pmiss = c(0.2, 0.3, 0.1)
  ))
}
stan_closed <- function(fns, dates, g, tobs, tref, win, pars, st, D, nerr,
                        entry = 0L, s = 1L) {
  in_rt <- !is.null(pars$pmiss)
  growth <- !is.null(pars$pgrowth)
  pp <- .cd_pairs(st)
  tb <- .cd_tables(st, length(pars$pmf), in_rt, pp)
  pmf <- lapply(pars$pmf, function(m) m[s, ])
  conv <- lapply(seq_len(nrow(pp$pairs)), function(p) {
    return(as.vector(.cd_conv_pmf(
      pars$pmf[[pp$pairs[p, 1]]][s, , drop = FALSE],
      pars$pmf[[pp$pairs[p, 2]]][s, , drop = FALSE]
    )))
  })
  rho <- if (growth) pars$pgrowth[s] else 0
  tab <- fns$chronodist_tables(
    pmf, lapply(pmf, cumsum), conv, lapply(conv, cumsum), rows(tb$lags),
    rows(tb$tails), rho, D, rep(1L, length(pmf)), rows(pp$pairs)
  )
  pm <- if (!in_rt) {
    rep(-1, length(dates))
  } else if (is.matrix(pars$pmiss)) {
    pars$pmiss[s, ]
  } else {
    rep(pars$pmiss[s], length(dates))
  }
  stan_dates <- dates
  stan_dates[is.na(stan_dates)] <- -100000L
  ix <- stan_index(.cd_row_index(
    matrix(stan_dates, 1), g, tobs, st, D, in_rt, length(pmf), pp
  ))
  kids <- .cd_kids(st)
  cf <- fns$chronodist_cf_kinds(
    pars$perror[s], pm, as.integer(in_rt), log(nerr), entry
  )
  lnorm <- if (growth) fns$chronodist_root_lnorm(rho, win) else log(win)
  # A root curve: its weights and their running sums, as the lpmf builds
  # them once per log density.
  on_curve <- !is.null(pars$lroot)
  wq <- if (on_curve) exp(pars$lroot[s, ]) else 1
  return(fns$chronodist_closed_ll(
    stan_dates, g, tobs, tref, win, ix[[1]], ix[[2]], ix[[3]], ix[[4]], 1L,
    cf, pmf,
    lapply(pmf, cumsum), conv, lapply(conv, cumsum), tab, rho,
    if (on_curve) 2L else as.integer(growth), lnorm, as.array(wq),
    c(0, cumsum(wq)), as.integer(in_rt), rows(st$order), st$depth,
    rows(kids$kids), rows(kids$below), rows(pp$index), rows(st$pdelay),
    rows(tb$lagid), rows(tb$tailid), D
  ))
}
toy_fns <- function(D = 6L) {
  toy <- toy_structure()
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  return(stan_fns(as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform"
  )))
}

# test -------------------------------------------------------------------------
st <- toy_structure()$st
fns <- toy_fns()
nerr <- 20L
withr::local_seed(26)
for (i in 1:150) {
    D <- sample(c(4L, 7L), 1)
    rt <- stats::runif(1) < 0.6
    growth <- stats::runif(1) < 0.5
    pars <- random_pars(D, rt, growth, stats::runif(1) < 0.5, 4)
    x <- random_case(st, D)
    win <- sample(c(1L, 9L, 20L), 1)
    entry <- if (rt) sample(c(0L, seq_along(st$events)), 1) else 0L
    tref <- x$tobs - sample(0:3, 1)
    up <- .cd_upward(
      x$dates, 1L, x$tobs, tref, win, pars, st, D, nerr,
      entry = entry
    )
    expected <- up$loglik[1] + up$lnorm[1]
    ll_stan <- stan_closed(
      fns, x$dates, 1L, x$tobs, tref, win, pars, st, D, nerr, entry
    )
    # A window that starts after every day the root can take leaves no
    # mass. Stan floors that, as it does any zero likelihood.
    if (expected == -Inf) {
      expect_lt(ll_stan, -600, label = paste(D, i))
      next
    }
    expect_equal(ll_stan, expected, tolerance = 1e-10, label = paste(D, i))
  }
