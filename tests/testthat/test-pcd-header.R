skip_on_cran()

header_data <- function() {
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

# What `epidist()` passes to `brms::brm()` for a `backend`, with the
# environment variables set while it runs. Nothing is compiled.
fit_args <- function(data, backend, vars) {
  capture <- function(...) {
    env <- Sys.getenv(vars, unset = NA, names = TRUE)
    return(list(args = list(...), env = env))
  }
  return(suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), backend = backend, fn = capture
  )))
}

test_that("epidist() compiles chronodist with the primarycensored header", {
  data <- header_data()
  code <- suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), fn = brms::make_stancode
  ))
  for (backend in c("cmdstanr", "rstan")) {
    want <- primarycensored::pcd_stan_compile_args(code, backend)
    # chronodist's Stan code uses functions the header provides.
    expect_gt(length(want$stan_model_args), 0)
    out <- fit_args(data, backend, names(want$env))
    for (arg in names(want$stan_model_args)) {
      expect_identical(
        out$args$stan_model_args[[arg]], want$stan_model_args[[arg]],
        label = paste(backend, arg)
      )
    }
    for (var in names(want$env)) {
      expect_true(
        grepl(want$env[[var]], out$env[[var]], fixed = TRUE),
        label = paste(backend, var)
      )
    }
  }
})

skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

# Compile chronodist Stan code with model methods, with or without the
# header. It is compiled again even if another test built the same code.
compile_header_model <- function(code, header) {
  margs <- list(
    cmdstanr::write_stan_file(code),
    compile_model_methods = TRUE, force_recompile = TRUE, quiet = TRUE
  )
  if (header) margs$user_header <- primarycensored::pcd_stan_header()
  return(do.call(cmdstanr::cmdstan_model, margs))
}

test_that("the header leaves the cmdstanr log density unchanged", {
  data <- header_data()
  build <- function(fn) {
    return(suppressMessages(epidist::epidist(
      data,
      family = brms::lognormal(), fn = fn
    )))
  }
  code <- build(brms::make_stancode)
  sdata <- unclass(build(brms::make_standata))
  plain <- compile_header_model(code, FALSE)
  with_header <- compile_header_model(code, TRUE)
  fit <- suppressWarnings(plain$sample(
    data = sdata, chains = 1, iter_warmup = 20, iter_sampling = 5,
    refresh = 0, seed = 1, show_messages = FALSE
  ))
  fit_h <- suppressWarnings(with_header$sample(
    data = sdata, chains = 1, iter_warmup = 1, iter_sampling = 1,
    refresh = 0, seed = 1, show_messages = FALSE
  ))
  upars <- fit$unconstrain_draws(format = "draws_matrix")
  for (j in seq_len(nrow(upars))) {
    u <- as.numeric(upars[j, ])
    expect_lt(abs(fit_h$log_prob(u) - fit$log_prob(u)), 1e-8)
    # The header's gradients are analytical, so they differ by rounding.
    expect_lt(max(abs(fit_h$grad_log_prob(u) - fit$grad_log_prob(u))), 1e-6)
  }
})
