# Fit chronofix and chronodist to the same Ebola cases and time them.
#
# chronodist is fitted twice. The first fit matches chronofix: a flat prior
# on onset and a maximum delay long enough for every recorded delay. The
# second puts a smooth curve over calendar time on onset (`primary =
# "curve"`), so missing onsets follow the shape of the outbreak.
#
# By default both run four chains one after another on one core and keep 500
# draws per chain. chronodist uses Stan's default 1000 warmup iterations.
# chronofix uses the chronofix-analysis settings (thinning by 8, a third of
# the steps as burn-in), stretched to 6000 steps so it also keeps 500 draws
# per chain. Stan compilation is timed separately.
#
# Environment variables:
#   CD_N     Number of cases (default 2000), sampled within pathway.
#   CD_WHICH "all" (default), "chronodist", "curve" or "chronofix".
#   CD_MAXDELAY Maximum delay of the chronodist fits (default 200).
#     The longest recorded delay is 186 days.
#   CD_CHAINS   Number of chains (default 4).
#   CD_WARMUP, CD_SAMPLING chronodist warmup and sampling iterations per
#     chain (default 1000 and 500).
#   CF_STEPS, CF_BURNIN, CF_THIN chronofix steps per chain, burn-in steps
#     and thinning (default 6000, a third of the steps and 8).
#   CD_TAG   Suffix of the cached fits, so short runs do not overwrite the
#     article's (default none).
#
# For a quick head to head of ESS per second, run one chain each with the
# same number of iterations, for example
#   CD_CHAINS=1 CD_WARMUP=1000 CD_SAMPLING=1000 CF_STEPS=2000 \
#     CF_BURNIN=1000 CF_THIN=1 CD_TAG=-ess Rscript data-raw/ebola-benchmark.R
#
# Run from the package root after data-raw/ebola-data.R:
#   Rscript data-raw/ebola-benchmark.R
# Writes data-raw/cache/bench-sample.rds, bench-chronodist.rds,
# bench-chronodist-curve.rds, bench-chronofix.rds and, when the chronodist
# and chronofix fits exist, bench-ess.csv, the ESS per second of each.

source(file.path("data-raw", "ebola-model.R"))

n <- env_int("CD_N", 2000L)
which <- Sys.getenv("CD_WHICH", "all")
chains <- env_int("CD_CHAINS", 4L)
max_delay <- env_int("CD_MAXDELAY", 200L)
warmup <- env_int("CD_WARMUP", 1000L)
draws <- env_int("CD_SAMPLING", 500L)
steps <- env_int("CF_STEPS", 6000L)
burnin <- env_int("CF_BURNIN", steps %/% 3L)
thin <- env_int("CF_THIN", 8L)
tag <- Sys.getenv("CD_TAG")
seed <- 20161208

ebola <- sample_cases(readRDS(file.path(cache, "ebola-linelist.rds")), n)
saveRDS(ebola, file.path(cache, "bench-sample.rds"))
# Wrong dates and onsets can fall from 15 days before the earliest recorded
# date, chronofix's date buffer.
date_min <- min(do.call(c, lapply(ebola[events], min, na.rm = TRUE))) - 15
suffix <- if (max_delay == 200L) "" else paste0("-D", max_delay)
cd_file <- file.path(cache, paste0("bench-chronodist", suffix, tag, ".rds"))
cf_file <- file.path(cache, paste0("bench-chronofix", tag, ".rds"))
curve_file <- file.path(
  cache, paste0("bench-chronodist-curve", suffix, tag, ".rds")
)

if (which %in% c("all", "chronodist")) {
  data <- as_epidist_chronodist_model(
    ebola, cd_delays(),
    pathway = "pathway", max_delay = max_delay,
    date_min = date_min, id = "row_id"
  )
  fit <- cd_fit_timed(data, chains, warmup = warmup, sampling = draws, seed)
  saveRDS(fit, cd_file)
  message("chronodist: ", paste(names(attr(fit, "cd_time")),
    round(attr(fit, "cd_time")),
    collapse = ", "
  ), " seconds")
}

if (which %in% c("all", "curve")) {
  data <- as_epidist_chronodist_model(
    ebola, cd_delays(),
    pathway = "pathway", max_delay = max_delay,
    date_min = date_min, id = "row_id", primary = "curve"
  )
  fit <- cd_fit_timed(data, chains, warmup = warmup, sampling = draws, seed)
  saveRDS(fit, curve_file)
  message("chronodist with a root curve: ", paste(
    names(attr(fit, "cd_time")), round(attr(fit, "cd_time")),
    collapse = ", "
  ), " seconds")
}

if (which %in% c("all", "chronofix")) {
  samples <- cf_fit_timed(
    ebola, steps,
    burnin = burnin, thin = thin, chains = chains, seed = seed
  )
  attr(samples, "cf_steps") <- c(steps = steps, burnin = burnin)
  saveRDS(samples, cf_file)
  message("chronofix: ", round(attr(samples, "cf_time")), " seconds")
}

if (file.exists(cd_file) && file.exists(cf_file)) {
  fit <- readRDS(cd_file)
  samples <- readRDS(cf_file)
  ct <- attr(fit, "cd_chain_time")
  lf <- attr(fit, "cd_leapfrog")
  cf_steps <- attr(samples, "cf_steps")
  if (is.null(cf_steps)) cf_steps <- c(steps = 6000, burnin = 2000)
  cf_total <- attr(samples, "cf_time")
  # chronofix costs the same per step in burn-in and after it.
  cf_burn <- cf_total * cf_steps[["burnin"]] / cf_steps[["steps"]]
  ess <- rbind(
    ess_per_second(
      "chronodist", cd_draws(fit), sum(ct$warmup), sum(ct$sampling),
      nrow(ct) * (warmup + draws), lf[["total"]]
    ),
    ess_per_second(
      "chronofix", cf_draws(samples), cf_burn, cf_total - cf_burn,
      nrow(ct) * cf_steps[["steps"]]
    )
  )
  ess$ratio <- ess$ess_per_s / ess$ess_per_s[ess$model == "chronofix"]
  utils::write.csv(
    ess, file.path(cache, paste0("bench-ess", tag, ".csv")),
    row.names = FALSE
  )
  print(ess)
}
