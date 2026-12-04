# Run time of chronodist against chronofix across data sizes.
#
# Simulates the chronofix-analysis baseline scenario: four
# pathways, nine gamma delays with means c(5, 6, 8, 11, 7, 9, 10, 12, 13)
# and a CV of 0.5, 20% of dates missing, 5% of recorded dates wrong and
# onsets from 2014-01-01 to 2015-01-01. The group size is scaled so there
# are `BENCH_N` individuals in total. The simulation is seeded by `BENCH_N`
# alone, so separate runs for each package fit the same data.
#
# Both packages run the same number of chains, in parallel with one core per
# chain, and keep the same number of draws per chain. chronofix uses the
# chronofix-analysis settings (src/sim_estim, thinning by 8 with a third of
# the steps as burn-in), stretched to 6000 steps by default so it keeps 500
# draws per chain. chronodist uses 1000 warmup iterations and the same number
# of kept draws. Stan compilation is timed separately from sampling.
#
# Each fit records, for every delay's mean and standard deviation and the
# error probability, the bulk and tail effective sample size (ESS). The
# headline is the wall time, including warmup or burn-in, per 1000 effective
# samples of the quantity with the lowest bulk ESS.
#
# Environment variables:
#   BENCH_N        Number of individuals (default 100), a multiple of 4.
#   BENCH_PACKAGE  "both" (default), "chronodist" or "chronofix".
#   BENCH_CHAINS   Number of chains (default 4).
#   BENCH_CORES    Chains run in parallel (default 4).
#   BENCH_DRAWS    Kept draws per chain (default 500).
#   BENCH_WARMUP   chronodist warmup iterations (default 1000).
#   BENCH_THIN     chronofix thinning factor (default 8).
#   BENCH_MAXDELAY chronodist maximum delay in days (default 35). The longest
#                  true delay has mean 13 and shape 4, so about 0.6% of it
#                  lies beyond 35 days. Gamma fits with a maximum delay of
#                  40 or more get stuck at the largest tree depth, as the
#                  far tail of the pmf underflows.
#   BENCH_OUT      Output directory (default data-raw/cache/benchmark).
#
# Run from the package root: Rscript data-raw/benchmark.R
# Writes one results file per package to BENCH_OUT, which
# data-raw/benchmark-combine.R combines.

library(chronodist)
library(brms)

# The aggregation step of chronodist may look covariates up in
# `formula$allvars`, which a `brmsformula` does not have, so covariates used
# only in distributional parameter formulas would be dropped. Give it a
# formula that carries them. The patch does nothing once the package finds
# covariates itself.
local({
  ns <- asNamespace("chronodist")
  method <- get("epidist_transform_data_model.epidist_chronodist_model", ns)
  if (any(grepl("formula$allvars", deparse(method), fixed = TRUE))) {
    patched <- function(data, family, formula, ...) {
      vars <- unique(c(
        all.vars(formula$formula), unlist(lapply(formula$pforms, all.vars))
      ))
      formula$allvars <- stats::as.formula(
        paste("~", paste(c("1", vars), collapse = " + "))
      )
      return(method(data, family, formula, ...))
    }
    registerS3method(
      "epidist_transform_data_model", "epidist_chronodist_model", patched,
      envir = asNamespace("epidist")
    )
  }
})

env_int <- function(x, default) {
  v <- Sys.getenv(x)
  return(if (nzchar(v)) as.integer(v) else default)
}

n <- env_int("BENCH_N", 100L)
which_pkg <- Sys.getenv("BENCH_PACKAGE", "both")
chains <- env_int("BENCH_CHAINS", 4L)
cores <- env_int("BENCH_CORES", 4L)
draws <- env_int("BENCH_DRAWS", 500L)
warmup <- env_int("BENCH_WARMUP", 1000L)
thin <- env_int("BENCH_THIN", 8L)
max_delay <- env_int("BENCH_MAXDELAY", 35L)
out_dir <- Sys.getenv("BENCH_OUT", file.path("data-raw", "cache", "benchmark"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
if (n %% 4L != 0L) stop("BENCH_N must be a multiple of 4.", call. = FALSE)

# chronofix-analysis keeps a third of its steps as burn-in.
steps <- 3L * thin * draws / 2L
burnin <- steps / 3L
seed <- 20140101L + n

groups <- c(
  "community-alive", "community-dead", "hospitalised-alive",
  "hospitalised-dead"
)
date_range <- as.integer(as.Date(c("2014-01-01", "2015-01-01")))

# chronofix-analysis src/sim_params/support.R, baseline scenario.
delay_info <- data.frame(
  stringsAsFactors = FALSE,
  from = c(
    "onset", "onset", "onset", "onset", "onset", "onset",
    "hospitalisation", "onset", "hospitalisation"
  ),
  to = c(
    "report", "report", "report", "report", "death", "hospitalisation",
    "discharge", "hospitalisation", "death"
  ),
  group = c(
    groups, "community-dead", "hospitalised-alive",
    "hospitalised-alive", "hospitalised-dead", "hospitalised-dead"
  ),
  distribution = "gamma",
  mean = c(5, 6, 8, 11, 7, 9, 10, 12, 13),
  cv = 0.5
)

simulate_benchmark <- function(n, seed) {
  set.seed(seed)
  sim <- chronofix::chronofix_simulate_data(
    n_per_group = rep(n / 4L, 4L), group_names = groups,
    delay_info = delay_info,
    error_params = list(prop_missing_data = 0.2, prob_error = 0.05),
    date_range = date_range
  )
  return(sim$observed_data)
}

# One definition per delay, shared across the pathways it applies to.
cd_delays <- function() {
  return(chronodist_delays(
    from = c("onset", "onset", "onset", "hospitalisation", "hospitalisation"),
    to = c("report", "death", "hospitalisation", "discharge", "death"),
    pathway = list(
      groups, "community-dead", groups[3:4], "hospitalised-alive",
      "hospitalised-dead"
    ),
    family = "gamma",
    name = c("report", "death", "hosp", "discharge", "hdeath")
  ))
}

# Onset to report differs by pathway and onset to hospitalisation by
# outcome, which within the hospitalised pathways is the pathway. The other
# delays apply to one pathway each. This gives the nine delays of chronofix.
cd_formula <- function() {
  return(bf(
    mu ~ 0 + group, shape ~ 0 + group,
    muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
    mudeath ~ 1, shapedeath ~ 1,
    mudischarge ~ 1, shapedischarge ~ 1,
    muhdeath ~ 1, shapehdeath ~ 1,
    perror ~ 1
  ))
}

# `0 + x` terms get flat priors by default, so give each delay's log mean
# (median around 7 days) and log shape a weakly informative one.
cd_prior <- function() {
  return(c(
    prior(normal(2, 1), class = "b"),
    prior(normal(1, 1), class = "b", dpar = "shape"),
    prior(normal(2, 1), class = "b", dpar = "muhosp"),
    prior(normal(1, 1), class = "b", dpar = "shapehosp")
  ))
}

cd_epidist <- function(data, ...) {
  return(epidist::epidist(
    data = data, formula = cd_formula(), family = Gamma(link = "log"),
    prior = cd_prior(), backend = "cmdstanr", ...
  ))
}

# Start every delay near a plausible mean (8 days) and shape (4) rather than
# Stan's default of uniform(-2, 2) on the unconstrained scale. Delays with a
# mean of a day or less put almost no mass in the tail of the maximum delay,
# and the log-likelihood is then not finite at initialisation.
cd_init <- function(model, standata) {
  pars <- names(model$variables()$parameters)
  pars <- grep("^(b|Intercept)(_|$)", pars, value = TRUE)
  return(function() {
    out <- lapply(pars, function(p) {
      value <- if (grepl("perror", p, fixed = TRUE)) {
        stats::qlogis(0.05)
      } else if (grepl("shape", p, fixed = TRUE)) {
        log(4)
      } else {
        log(8)
      }
      if (startsWith(p, "Intercept")) {
        return(value + stats::runif(1, -0.2, 0.2))
      }
      # brms sizes population-level effects by `Kc` when the formula has an
      # intercept and by `K` when it does not.
      suffix <- sub("^b", "", p)
      size <- standata[[paste0("Kc", suffix)]]
      if (is.null(size)) size <- standata[[paste0("K", suffix)]]
      return(array(value + stats::runif(size, -0.2, 0.2), dim = size))
    })
    names(out) <- pars
    return(out)
  })
}

# Fit through cmdstanr directly so compilation and sampling are timed
# separately, then hand the draws back to brms for post-processing.
fit_chronodist <- function(obs) {
  obs$outcome <- ifelse(grepl("dead", obs$group, fixed = TRUE), "dead", "alive")
  cd_data <- as_epidist_chronodist_model(
    obs, cd_delays(),
    pathway = "group", max_delay = max_delay, real_time = FALSE, id = "id"
  )
  code <- cd_epidist(cd_data, fn = brms::make_stancode)
  standata <- cd_epidist(cd_data, fn = brms::make_standata)
  t0 <- Sys.time()
  model <- cmdstanr::cmdstan_model(
    cmdstanr::write_stan_file(code),
    force_recompile = TRUE
  )
  compile <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  t0 <- Sys.time()
  cfit <- model$sample(
    data = unclass(standata), chains = chains, parallel_chains = cores,
    iter_warmup = warmup, iter_sampling = draws, seed = seed,
    init = cd_init(model, standata), refresh = 100
  )
  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  fit <- cd_epidist(cd_data, empty = TRUE)
  fit$fit <- brms::read_csv_as_stanfit(cfit$output_files(), model = model)
  fit <- brms::rename_pars(fit)

  st <- attr(cd_data, "structure")
  delays <- attr(cd_data, "delays")
  rows <- fit$data[match(st$pathways, st$pathways[fit$data$cd_pathway]), ]
  dd <- chronodist_delay_draws(fit, newdata = rows)
  dd$pathway <- st$pathways[rows$cd_pathway[dd$.row]]
  k <- match(dd$delay, paste(delays$from, "to", delays$to))
  applies <- mapply(function(k, p) p %in% delays$pathway[[k]], k, dd$pathway)
  dd <- dd[applies, ]
  per_chain <- brms::ndraws(fit) / brms::nchains(fit)
  dd$.chain <- (dd$.draw - 1L) %/% per_chain + 1L
  dd$.iteration <- (dd$.draw - 1L) %% per_chain + 1L
  pe <- posterior::as_draws_df(fit, variable = "b_perror_Intercept")
  long <- rbind(
    long_draws(dd, "mean"), long_draws(dd, "sd"),
    data.frame(
      stringsAsFactors = FALSE,
      quantity = "error probability", .chain = pe$.chain,
      .iteration = pe$.iteration, value = stats::plogis(pe$b_perror_Intercept)
    )
  )
  sdiag <- cfit$diagnostic_summary(quiet = TRUE)
  return(list(
    draws = long,
    fit = data.frame(
      compile_s = compile, wall_s = wall,
      chain_s = sum(cfit$time()$chains$total),
      unique_rows = standata$N, max_delay = max_delay,
      warmup = warmup, steps = NA_integer_, burnin = NA_integer_,
      thin = 1L, divergent = sum(sdiag$num_divergent),
      max_treedepth = max(
        posterior::as_draws_df(cfit$sampler_diagnostics())$treedepth__
      )
    )
  ))
}

fit_chronofix <- function(obs) {
  control <- chronofix::chronofix_mcmc_control(
    n_steps = steps, burnin = burnin, thinning_factor = thin,
    n_chains = chains, parallel = cores > 1L, n_workers = cores,
    earliest_possible_date = "2014-01-01",
    latest_possible_date = "2015-01-01"
  )
  hyper <- chronofix::chronofix_hyperparameters(
    gamma_shape_prior_shape = 1, gamma_shape_prior_rate = 0.1,
    gamma_mean_prior_shape = 2, gamma_mean_prior_scale = 10
  )
  set.seed(seed)
  t0 <- Sys.time()
  samples <- chronofix::chronofix_mcmc(
    obs, delay_info[c("from", "to", "group", "distribution")], hyper,
    control = control
  )
  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  pars <- t(samples$pars)
  chain <- attr(samples, "chain")
  iteration <- stats::ave(chain, chain, FUN = seq_along)
  dm <- samples$delay_map
  dd <- do.call(rbind, lapply(seq_len(nrow(dm)), function(i) {
    m <- pars[, paste0("delay", i, "_mean")]
    shape <- pars[, paste0("delay", i, "_shape")]
    return(data.frame(
      stringsAsFactors = FALSE,
      delay = paste(dm$from[i], "to", dm$to[i]), pathway = dm$group[i],
      .chain = chain, .iteration = iteration, mean = m, sd = m / sqrt(shape)
    ))
  }))
  long <- rbind(
    long_draws(dd, "mean"), long_draws(dd, "sd"),
    data.frame(
      stringsAsFactors = FALSE,
      quantity = "error probability", .chain = chain,
      .iteration = iteration, value = pars[, "prob_error"]
    )
  )
  return(list(
    draws = long,
    fit = data.frame(
      compile_s = NA_real_, wall_s = wall, chain_s = NA_real_,
      unique_rows = NA_integer_, max_delay = NA_integer_,
      warmup = NA_integer_, steps = steps, burnin = burnin, thin = thin,
      divergent = NA_integer_, max_treedepth = NA_integer_
    )
  ))
}

# One row per draw of a delay's mean or sd, labelled by delay and pathway.
long_draws <- function(dd, stat) {
  return(data.frame(
    stringsAsFactors = FALSE,
    quantity = paste0(dd$delay, " (", dd$pathway, ") ", stat),
    .chain = dd$.chain, .iteration = dd$.iteration, value = dd[[stat]]
  ))
}

# Bulk and tail ESS and Rhat of each quantity from its iteration by chain
# matrix.
ess_table <- function(draws) {
  out <- lapply(split(draws, draws$quantity), function(d) {
    d <- d[order(d$.chain, d$.iteration), ]
    m <- matrix(d$value, ncol = length(unique(d$.chain)))
    return(data.frame(
      stringsAsFactors = FALSE,
      quantity = d$quantity[1], ess_bulk = posterior::ess_bulk(m),
      ess_tail = posterior::ess_tail(m), rhat = posterior::rhat(m)
    ))
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  return(out)
}

pkg_version <- function(p) {
  if (!requireNamespace(p, quietly = TRUE)) {
    return(paste(p, "not installed"))
  }
  desc <- utils::packageDescription(p)
  repo <- c(desc$Repository, desc$RemoteType, "local")[1]
  sha <- desc$RemoteSha
  sha <- if (is.null(sha)) "" else paste0("@", substr(sha, 1, 7))
  return(paste0(p, " ", desc$Version, " (", repo, sha, ")"))
}

runner_info <- function() {
  cpu <- NA_character_
  cpuinfo <- file.path("", "proc", "cpuinfo")
  if (file.exists(cpuinfo)) {
    info <- readLines(cpuinfo)
    model <- grep("^model name", info, value = TRUE)
    if (length(model) > 0) cpu <- trimws(sub("^[^:]*:", "", model[1]))
  }
  cmdstan <- tryCatch(cmdstanr::cmdstan_version(), error = function(e) NA)
  pkgs <- c(
    "chronodist", "epidist", "primarycensored", "brms", "cmdstanr",
    "posterior", "chronofix", "monty"
  )
  return(data.frame(
    stringsAsFactors = FALSE,
    cpu = cpu, cores_detected = parallel::detectCores(),
    os = paste(
      Sys.getenv("ImageOS", Sys.info()[["sysname"]]),
      Sys.getenv("ImageVersion")
    ),
    runner = Sys.getenv("RUNNER_NAME", NA_character_),
    git_sha = Sys.getenv("GITHUB_SHA", NA_character_),
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    cmdstan_version = as.character(cmdstan),
    versions = paste(vapply(pkgs, pkg_version, character(1)),
      collapse = "; "
    ),
    date = format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC")
  ))
}

obs <- simulate_benchmark(n, seed)
date_cols <- setdiff(names(obs), c("id", "group"))
data_sum <- sum(as.integer(as.Date(unlist(obs[date_cols]))), na.rm = TRUE)
pkgs <- if (which_pkg == "both") c("chronodist", "chronofix") else which_pkg

for (pkg in pkgs) {
  message("Fitting ", pkg, " to ", n, " individuals.")
  res <- if (pkg == "chronodist") fit_chronodist(obs) else fit_chronofix(obs)
  ess <- ess_table(res$draws)
  fit <- res$fit
  # A quantity whose chains do not move has no ESS. Its NA carries through
  # so the fit is not reported as faster than it is.
  fit$min_ess_bulk <- min(ess$ess_bulk)
  fit$median_ess_bulk <- stats::median(ess$ess_bulk)
  fit$min_ess_tail <- min(ess$ess_tail)
  fit$median_ess_tail <- stats::median(ess$ess_tail)
  fit$s_per_1000_ess <- 1000 * fit$wall_s / fit$min_ess_bulk
  fit$s_per_1000_ess_median <- 1000 * fit$wall_s / fit$median_ess_bulk
  out <- cbind(
    data.frame(
      stringsAsFactors = FALSE,
      package = pkg, n = n, data_rows = nrow(obs), data_sum = data_sum,
      chains = chains, cores = cores, draws_per_chain = draws
    ),
    fit, ess, runner_info()
  )
  file <- file.path(out_dir, paste0("benchmark-", pkg, "-", n, ".csv"))
  utils::write.csv(out, file, row.names = FALSE)
  message(
    pkg, ": ", round(fit$wall_s), " s wall, minimum bulk ESS ",
    round(fit$min_ess_bulk), ", ", signif(fit$s_per_1000_ess, 3),
    " s per 1000 effective samples."
  )
}
