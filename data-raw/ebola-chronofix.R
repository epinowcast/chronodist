# Fit chronofix to the same Ebola cases as data-raw/ebola-fit.R.
#
# Uses the delay map, hyperparameters and MCMC settings of chronofix-analysis
# (src/ebola_fit/ebola_fit.R, commit 3c1317d). Needs chronofix
# (remotes::install_github("epic-ic/chronofix")).
#
# Environment variables:
#   CF_STEPS   Number of MCMC steps per chain (default 3000, as
#              chronofix-analysis). Must be a multiple of 24.
#   CF_WORKERS Parallel workers (default 4). Set to 1 to run the four chains
#              one after another on one core.
#
# Run from the package root after data-raw/ebola-fit.R:
#   Rscript data-raw/ebola-chronofix.R
# Writes data-raw/cache/ebola-chronofix-samples.rds.

library(chronofix)

cache <- file.path("data-raw", "cache")
ebola <- readRDS(file.path(cache, "ebola-sample.rds"))
steps <- Sys.getenv("CF_STEPS")
steps <- if (nzchar(steps)) as.integer(steps) else 3000L
workers <- Sys.getenv("CF_WORKERS")
workers <- if (nzchar(workers)) as.integer(workers) else 4L

events <- c("onset", "case_report", "hospitalisation", "outcome_report")
data <- data.frame(row_id = ebola$row_id, group = ebola$pathway)
for (e in events) data[[e]] <- format(ebola[[e]])
data[events][data[events] == "NA"] <- NA
data <- chronofix_prepare_data(data, id = "row_id")

delay_map <- data.frame(
  from = c(
    "onset", "onset", "onset", "onset", "onset", "onset",
    "hospitalisation", "onset", "hospitalisation"
  ),
  to = c(
    "case_report", "case_report", "case_report", "case_report",
    "outcome_report", "hospitalisation",
    "outcome_report", "hospitalisation", "outcome_report"
  ),
  group = c(
    "community-alive", "community-dead", "hospitalised-alive",
    "hospitalised-dead", "community-dead", "hospitalised-alive",
    "hospitalised-alive", "hospitalised-dead", "hospitalised-dead"
  ),
  distribution = "gamma"
)

control <- chronofix_mcmc_control(
  n_steps = steps,
  burnin = steps %/% 3,
  thinning_factor = 8,
  n_chains = 4,
  parallel = workers > 1,
  n_workers = workers,
  date_buffer = 15
)

hyperparameters <- chronofix_hyperparameters(
  gamma_shape_prior_shape = 1,
  gamma_shape_prior_rate = 0.1,
  gamma_mean_prior_shape = 2,
  gamma_mean_prior_scale = 10
)

set.seed(20161208)
start <- Sys.time()
samples <- chronofix_mcmc(data, delay_map, hyperparameters, control = control)
runtime <- as.numeric(difftime(Sys.time(), start, units = "secs"))
message("chronofix took ", round(runtime / 60, 1), " minutes.")
attr(samples, "cf_runtime") <- runtime
attr(samples, "cf_delay_map") <- delay_map
saveRDS(samples, file.path(cache, "ebola-chronofix-samples.rds"))
