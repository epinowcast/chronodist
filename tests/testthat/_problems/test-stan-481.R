# Extracted from test-stan.R:481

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

# test -------------------------------------------------------------------------
toy <- toy_structure()
D <- 6L
ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
data <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform"
  )
fns <- stan_fns(data)
nerr <- 30L
win <- 15L
ev <- c("onset", "report", "hosp", "death")
for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, n = 1, growth = growth)
    pg <- if (growth) pars$pgrowth else 0
    for (entry in match(c("hosp", "report", "death"), toy$st$events)) {
      lnorm <- fns$chronodist_cond_lnorm(
        lapply(pars$pmf, function(m) m[1, ]), toy$st$parent[1, ],
        toy$st$pdelay[1, ], toy$st$order[1, ], entry, toy$st$depth[1], win,
        pg, as.integer(growth), numeric(1), rep(pars$pmiss, 4), D
      )
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        up <- .cd_upward(
          dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D, nerr,
          entry = entry
        )
        sd <- dates
        sd[is.na(sd)] <- -100000L
        ll_stan <- stan_ll(
          fns,
          sd, 1L, x$tobs, x$tobs, win,
          lapply(pars$pmf, function(m) m[1, ]),
          pars$perror, rep(pars$pmiss, 4), pg, as.integer(growth),
          numeric(1), rows(toy$st$active), rows(toy$st$parent),
          rows(toy$st$pdelay),
          rows(toy$st$order),
          toy$st$depth, D, log(nerr), entry
        )
        expect_equal(ll_stan - lnorm, up$loglik,
          tolerance = 1e-6,
          label = paste(case, entry, growth)
        )
      }
    }
  }
