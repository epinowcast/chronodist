skip_on_cran()
skip_if_no_cmdstan()

# Compile a model, with or without threading.
compile_model <- function(code, threads) {
  return(compile_cmdstan_model(
    code,
    cpp_options = if (threads) list(stan_threads = TRUE) else list()
  ))
}

# A few draws, so there are unconstrained parameters to evaluate at.
run_model <- function(mod, sdata, threads) {
  sargs <- list(
    data = unclass(sdata), chains = 1, iter_warmup = 20,
    iter_sampling = 5, refresh = 0, seed = 1, show_messages = FALSE
  )
  # One thread still splits the rows into slices of the grain size.
  if (threads) sargs$threads_per_chain <- 1
  return(suppressWarnings(do.call(mod$sample, sargs)))
}

# The threaded and unthreaded models agree in log density and gradient.
expect_same_density <- function(data, form) {
  build <- function(fn, threads = NULL) {
    return(suppressMessages(epidist::epidist(
      data,
      formula = form, family = brms::lognormal(), fn = fn,
      threads = threads
    )))
  }
  # A small grain size gives many slices.
  thr <- brms::threading(2, grainsize = 3)
  mod_u <- compile_model(build(brms::make_stancode), FALSE)
  mod_t <- compile_model(build(brms::make_stancode, thr), TRUE)
  fit_u <- run_model(mod_u, build(brms::make_standata), FALSE)
  fit_t <- run_model(mod_t, build(brms::make_standata, thr), TRUE)
  expect_true(all(is.finite(fit_t$draws("lp__"))))
  upars <- fit_u$unconstrain_draws(format = "draws_matrix")
  for (j in seq_len(nrow(upars))) {
    u <- as.numeric(upars[j, ])
    expect_lt(abs(fit_t$log_prob(u) - fit_u$log_prob(u)), 1e-10)
    expect_lt(
      max(abs(fit_t$grad_log_prob(u) - fit_u$grad_log_prob(u))), 1e-8
    )
  }
  return(invisible(build(brms::make_standata)))
}

test_that("a threaded fit matches the unthreaded log density", {
  withr::local_seed(1)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  obs <- sim$observed
  # Several strata, so slices cut across them.
  obs$grp <- rep_len(c("a", "b", "c"), nrow(obs))
  # Per-row observation times, so rows differ in their normaliser.
  last <- do.call(pmax, c(obs[c("onset", "report", "hosp")], na.rm = TRUE))
  obs$obs <- pmax(last, as.Date("2025-02-10"))
  # Duplicate rows, so some aggregated rows have weights above one.
  obs <- rbind(obs, obs[1:10, ])
  data <- suppressMessages(as_epidist_chronodist_model(
    obs, delays,
    obs_date = "obs", max_delay = 15, primary = "uniform"
  ))
  sdata <- expect_same_density(
    data, brms::bf(mu ~ grp, perror ~ grp, pmiss ~ grp)
  )
  expect_true(any(sdata$vreal1 > 1))
})

test_that("a threaded fit with a root curve matches the unthreaded one", {
  withr::local_seed(2)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    30, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10"),
    obs_date = as.Date("2025-02-10")
  )
  data <- suppressMessages(as_epidist_chronodist_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-10"), max_delay = 15, primary = "curve",
    date_min = as.Date("2025-01-01")
  ))
  # The rows holding the curve's window fall in several slices.
  expect_same_density(
    data, brms::bf(mu ~ 1, lroot ~ s(root_day, k = 5))
  )
})

test_that("a threaded fit with open pathways matches the unthreaded one", {
  withr::local_seed(3)
  delays <- chronodist_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
    pathway = list(c("alive", "dead"), "dead", "alive"),
    name = c("hosp", "death", "discharge")
  )
  end <- as.Date("2025-03-01")
  sim <- simulate_chronodist(
    40, delays,
    mean = c(4, 6, 10), sd = c(2, 3, 4),
    pathway_probs = c(alive = 0.6, dead = 0.4),
    start = as.Date("2025-01-01"), end = end, obs_date = end
  )
  obs <- sim$observed
  # The pathway is known only once the outcome is recorded.
  obs$pathway <- NA_character_
  obs$pathway[!is.na(obs$death)] <- "dead"
  obs$pathway[!is.na(obs$discharge)] <- "alive"
  obs$grp <- rep_len(c("a", "b"), nrow(obs))
  data <- suppressMessages(as_epidist_chronodist_model(
    obs, delays,
    pathway = "pathway", obs_date = end, max_delay = 15,
    primary = "uniform"
  ))
  expect_true(attr(data, "cd_open"))
  expect_same_density(data, brms::bf(mu ~ grp, ppathdead ~ grp))
})
