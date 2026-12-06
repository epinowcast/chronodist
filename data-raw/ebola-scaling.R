# ESS per second of chronodist and chronofix against line-list size.
#
# Each run fits one package to N Ebola cases with one chain on one core.
# chronodist runs 500 warmup and 500 sampling iterations with a maximum delay
# of 60 days. chronofix runs 2000 steps without thinning and keeps the second
# half. Speed is the smallest bulk ESS over every delay's mean and sd and the
# error probability, divided by the sampling time.
#
# Environment variables:
#   SC_PKG   "chronodist", "chronofix" or "summary". "summary" collects the
#            runs that exist into vignettes/articles/ebola-scaling.rds.
#   CD_N     Number of cases (default 500), sampled within pathway.
#   CF_STEPS chronofix steps (default 2000), half of them burn-in. The
#            article used 1500 steps for 2000 cases and 1000 for 5000.
#
# Run from the package root after data-raw/ebola-data.R, one run at a time:
#   for n in 250 500 1000 2000 5000; do
#     SC_PKG=chronodist CD_N=$n Rscript data-raw/ebola-scaling.R
#     SC_PKG=chronofix CD_N=$n Rscript data-raw/ebola-scaling.R
#   done
#   SC_PKG=summary Rscript data-raw/ebola-scaling.R
# Writes data-raw/cache/scale-<package>-<N>.rds for each run.

source(file.path("data-raw", "ebola-model.R"))

pkg <- Sys.getenv("SC_PKG", "chronodist")
n <- env_int("CD_N", 500L)
seed <- 20161208

if (pkg == "summary") {
  files <- list.files(cache, "^scale-.*\\.rds$", full.names = TRUE)
  runs <- lapply(files, function(f) {
    r <- readRDS(f)
    # Older chronofix runs stored burn-in and kept steps under other names,
    # and older chronodist runs split their iterations evenly.
    warmup <- c(r[["warmup"]], r[["burnin"]], r[["iterations"]] / 2)[1]
    sampling <- c(r[["sampling"]], r[["kept"]], r[["iterations"]] / 2)[1]
    return(data.frame(
      stringsAsFactors = FALSE,
      package = r$model, n = r$n, ess_per_s = r$ess_per_s,
      min_ess_bulk = r$min_ess_bulk, sampling_s = r$sampling_s,
      warmup = warmup, sampling = sampling
    ))
  })
  scaling <- do.call(rbind, runs)
  scaling <- scaling[order(scaling$package, scaling$n), ]
  rownames(scaling) <- NULL
  out <- file.path("vignettes", "articles", "ebola-scaling.rds")
  saveRDS(scaling, out)
  print(scaling)
  quit(save = "no")
}

ebola <- sample_cases(readRDS(file.path(cache, "ebola-linelist.rds")), n)
if (pkg == "chronodist") {
  warmup <- 500L
  sampling <- 500L
  data <- as_epidist_chronodist_model(
    ebola, cd_delays(),
    pathway = "pathway", obs_time = Inf, max_delay = 60L, id = "row_id"
  )
  fit <- cd_fit_timed(data, 1L, warmup = warmup, sampling = sampling, seed)
  ct <- attr(fit, "cd_chain_time")
  res <- ess_per_second(
    "chronodist", cd_draws(fit), sum(ct$warmup), sum(ct$sampling),
    warmup + sampling, attr(fit, "cd_leapfrog")[["total"]]
  )
} else {
  steps <- env_int("CF_STEPS", 2000L)
  burnin <- steps %/% 2L
  samples <- cf_fit_timed(
    ebola, steps,
    burnin = burnin, thin = 1L, chains = 1L, seed = seed
  )
  # chronofix costs the same per step in burn-in and after it.
  per_step <- attr(samples, "cf_time") / steps
  draws <- cf_draws(samples)
  res <- ess_per_second(
    "chronofix", draws, per_step * burnin,
    per_step * max(draws$.iteration), steps
  )
  warmup <- burnin
  sampling <- max(draws$.iteration)
}
res$warmup <- warmup
res$sampling <- sampling
res$n <- nrow(ebola)
saveRDS(res, file.path(cache, paste0("scale-", pkg, "-", n, ".rds")))
print(res)
