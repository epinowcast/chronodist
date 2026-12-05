# Fit chronodist and chronofix to the same Ebola cases and time both.
#
# Both run four chains one after another on one core and keep 500 draws per
# chain. chronodist uses Stan's default 1000 warmup iterations. chronofix
# uses the chronofix-analysis settings (thinning by 8, a third of the steps
# as burn-in), stretched to 6000 steps so it also keeps 500 draws per chain.
# Stan compilation is timed separately.
#
# Environment variables:
#   CD_N     Number of cases (default 500), sampled within pathway.
#   CD_WHICH "both" (default), "chronodist" or "chronofix".
#   CD_MAXDELAY Maximum delay of the chronodist fit (default 60).
#   CD_CHAINS   Number of chains (default 4).
#
# Run from the package root after data-raw/ebola-data.R:
#   Rscript data-raw/ebola-benchmark.R
# Writes data-raw/cache/bench-sample.rds, bench-chronodist.rds and
# bench-chronofix.rds.

source(file.path("data-raw", "ebola-model.R"))

n <- env_int("CD_N", 500L)
which <- Sys.getenv("CD_WHICH", "both")
chains <- env_int("CD_CHAINS", 4L)
max_delay <- env_int("CD_MAXDELAY", 60L)
draws <- 500L
seed <- 20161208

ebola <- sample_cases(readRDS(file.path(cache, "ebola-linelist.rds")), n)
saveRDS(ebola, file.path(cache, "bench-sample.rds"))

if (which %in% c("both", "chronodist")) {
  data <- as_epidist_chronodist_model(
    ebola, cd_delays(),
    pathway = "pathway", max_delay = max_delay, type = "retrospective",
    id = "row_id"
  )
  fit <- cd_fit_timed(data, chains, warmup = 1000, sampling = draws, seed)
  suffix <- if (max_delay == 60L) "" else paste0("-D", max_delay)
  saveRDS(fit, file.path(cache, paste0("bench-chronodist", suffix, ".rds")))
  message("chronodist: ", paste(names(attr(fit, "cd_time")),
    round(attr(fit, "cd_time")),
    collapse = ", "
  ), " seconds")
}

if (which %in% c("both", "chronofix")) {
  steps <- 6000L
  samples <- cf_fit_timed(
    ebola, steps,
    burnin = steps / 3, thin = 8, chains = chains, seed = seed
  )
  saveRDS(samples, file.path(cache, "bench-chronofix.rds"))
  message("chronofix: ", round(attr(samples, "cf_time")), " seconds")
}
