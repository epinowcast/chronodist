skip_on_cran()
# Opt in: rstan compiles can break with header updates (stan-dev/rstan#1204).
skip_if_not(nzchar(Sys.getenv("CHRONODIST_TEST_RSTAN")), "rstan test is opt-in")
skip_if_not_installed("rstan")
# rstan compiles against these headers but does not install them.
skip_if_not_installed("BH")
skip_if_not_installed("RcppEigen")

rstan_data <- function() {
  set.seed(1)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  obs <- as.Date("2025-02-20")
  sim <- simulate_chronodist(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = obs, obs_time = obs
  )
  return(suppressMessages(as_epidist_chronodist_model(
    sim$observed, delays,
    obs_time = obs, max_delay = 15
  )))
}

# Draw `i` of `fit` as the named parameter list that `rstan::unconstrain_pars()`
# takes for the model of `template`. Empty parameters have no draws.
draw_pars <- function(fit, template, i) {
  draws <- rstan::extract(fit, permuted = FALSE)[i, 1, ]
  pars <- template@model_pars
  pars <- pars[pars != "lp__"]
  return(lapply(stats::setNames(pars, pars), function(p) {
    dims <- template@par_dims[[p]]
    if (length(dims) > 0 && prod(dims) == 0) {
      return(array(numeric(0), dim = dims))
    }
    vals <- unname(draws[grep(paste0("^", p, "(\\[|$)"), names(draws))])
    if (length(dims) == 0) {
      return(vals)
    }
    return(array(vals, dim = dims))
  }))
}

test_that("a fit with the default rstan backend runs", {
  data <- rstan_data()
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), chains = 1, cores = 1,
    iter = 200, refresh = 0, seed = 1
  )))
  expect_identical(fit$backend, "rstan")
  expect_true(all(is.finite(brms::log_lik(fit))))

  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
    "CmdStan not installed"
  )
  cfit <- suppressWarnings(suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 200, refresh = 0, seed = 1, rename = FALSE,
    # Keep the smooth's raw coefficients, which brms drops by default.
    save_pars = brms::save_pars(all = TRUE)
  )))
  # rstan's log density at cmdstanr's draws matches cmdstanr's `lp__`.
  lp <- rstan::extract(cfit$fit, pars = "lp__", permuted = FALSE)[, 1, 1]
  idx <- c(10, 50, 100)
  rstan_lp <- vapply(idx, function(i) {
    upars <- rstan::unconstrain_pars(fit$fit, draw_pars(cfit$fit, fit$fit, i))
    return(rstan::log_prob(fit$fit, upars))
  }, numeric(1))
  expect_equal(rstan_lp, unname(lp[idx]), tolerance = 1e-6)
})
