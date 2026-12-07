# Helpers for tests that call the chronodist Stan functions from R.

stan_cache <- new.env()

# The functions block of a model for `data`: the primarycensored and
# chronodist functions and the lpmf generated for `data`. `...` goes to
# .cd_stan_lpmf().
cd_functions_code <- function(data, ...) {
  return(paste(
    "functions {",
    .cd_pcd_stan_functions(),
    .cd_stan_functions(),
    .cd_stan_lpmf(data, ...),
    "}",
    sep = "\n"
  ))
}

# Skips a test that compiles Stan code where CmdStan is not available.
skip_if_no_cmdstan <- function() {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
    "CmdStan not installed"
  )
  return(invisible(NULL))
}

# The Stan functions for `data`, compiled standalone. Each distinct
# functions block is compiled once per session. The file name holds a hash
# of the code, so it is the cache key.
compile_cd_functions <- function(data) {
  path <- cmdstanr::write_stan_file(cd_functions_code(data))
  key <- basename(path)
  if (is.null(stan_cache[[key]])) {
    mod <- cmdstanr::cmdstan_model(
      path,
      force_recompile = FALSE,
      compile_standalone = TRUE
    )
    stan_cache[[key]] <- mod$functions
  }
  return(stan_cache[[key]])
}

# Rows of a matrix as a list, as Stan takes a two-dimensional array.
rows <- function(m) {
  return(lapply(seq_len(nrow(m)), function(i) {
    return(m[i, ])
  }))
}

# A three-dimensional array as nested lists, as Stan data.
slabs <- function(a) {
  return(lapply(seq_len(dim(a)[1]), function(i) {
    return(rows(matrix(a[i, , ], dim(a)[2])))
  }))
}

# Number of pathway and recorded-pattern keys of far rows.
nf <- function(st) {
  return(as.integer(nrow(st$active) * 2^ncol(st$active)))
}

# Output of .cd_row_index() as the lpmf's named arguments.
stan_index <- function(ix) {
  return(list(
    cfcol = rows(ix$cfcol), root = rows(ix$root),
    basis = slabs(ix$basis), term_offset = slabs(ix$offset),
    far = as.array(ix$far), late = as.array(ix$late),
    mpat = rows(ix$mpat)
  ))
}

# Output of .cd_kids() as the lpmf's named arguments.
stan_kids <- function(st) {
  kids <- .cd_kids(st)
  return(list(kids = rows(kids$kids), below = rows(kids$below)))
}

# The row and pathway indices of a prepared data set, as the lpmf's named
# arguments. With `near_only`, every row takes the full path, as if near
# its observation time, and sums every root itself.
data_idx_args <- function(data, near_only = FALSE) {
  st <- attr(data, "structure")
  ix <- .cd_data_index(data)
  if (near_only) {
    ix <- .cd_row_index(
      data_dates(data), data$cd_pathway, data$cd_tobs, st,
      attr(data, "max_delay"), nrow(attr(data, "delays")),
      far = ifelse(.cd_is_inf(data$cd_tobs), ix$far, 0L),
      split = FALSE
    )
  }
  return(c(stan_index(ix), stan_kids(st)))
}

# Each stratum's rows, pathways and delay pmfs, as the lpmf's named
# arguments. Data that has not been through
# epidist_transform_data_model() is one stratum.
data_strata_args <- function(data) {
  if (is.null(attr(data, "cd_srow"))) {
    attr(data, "cd_srow") <- 1L
    attr(data, "cd_spmf") <- matrix(1L, 1, nrow(attr(data, "delays")))
  }
  s <- .cd_strata(data)
  return(list(
    srange = rows(s$range), spaths = rows(s$paths), spmf = rows(s$pmf)
  ))
}

# The recorded dates of a prepared data set, one column per event.
data_dates <- function(data) {
  n_e <- length(attr(data, "structure")$events)
  return(as.matrix(data[paste0("cd_d", seq_len(n_e))]))
}

# Named arguments of chronodist_lpmf() for the rows of `data`.
# `dpars` is a named list of parameters, each a value shared by every row or
# a vector over rows. Parameters the model fixes (see .cd_fixed()) take
# their fixed value unless given. `dates` is a row by event matrix of
# recorded dates.
# `strata` and `index` are as from data_strata_args() and data_idx_args().
# Arguments in `...` replace those of the same name, so a test gives only
# what differs from `data`.
cd_lpmf_args <- function(data, dpars, dates = data_dates(data),
                         strata = data_strata_args(data),
                         index = data_idx_args(data), ...) {
  st <- attr(data, "structure")
  pp <- .cd_pairs(st)
  tabs <- .cd_tables(st, nrow(attr(data, "delays")), TRUE, pp)
  d <- lapply(seq_len(ncol(dates)), function(e) {
    return(as.integer(dates[, e]))
  })
  names(d) <- paste0("d", seq_len(ncol(dates)))
  out <- c(
    list(
      y = data$y, g = data$cd_pathway, tobs = data$cd_tobs,
      tref = data$cd_tref, win = data$cd_win
    ),
    d,
    list(
      stratum = data$cd_stratum, w = data$n,
      active = rows(st$active), parent = rows(st$parent),
      pdelay = rows(st$pdelay), order = rows(st$order), depth = st$depth,
      reach = .cd_reach(st, attr(data, "max_delay"))
    ),
    strata,
    list(
      D = max(attr(data, "max_delay")),
      Dk = as.array(unname(attr(data, "max_delay"))), NF = nf(st),
      entry = .cd_entry_index(attr(data, "entry"), st),
      pairs = rows(pp$pairs), pair = rows(pp$index), closed = pp$closed,
      lags = rows(tabs$lags), tails = rows(tabs$tails),
      lagid = rows(tabs$lagid), tailid = rows(tabs$tailid)
    ),
    index,
    list(start = 1L, primary_params = numeric(0))
  )
  over <- list(...)
  out[names(over)] <- over
  out <- c(out, lapply(dpars, rep_len, length.out = nrow(dates)))
  # Parameters the model fixes, such as offsets no formula names, are one
  # value each.
  fixed <- .cd_fixed(data)
  fixed <- fixed[setdiff(names(fixed), names(dpars))]
  out[names(fixed)] <- fixed
  return(out)
}
