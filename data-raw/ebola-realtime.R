# Fit chronodist to the Ebola line list as it would have looked partway
# through the epidemic.
#
# The line list is cut at CD_TRUNC: cases with no date recorded by then are
# dropped and later dates are removed. The same cases are fitted twice, in
# real time (`real_time = TRUE`), which accounts for events that have not
# happened yet, and retrospectively (`real_time = FALSE`), which treats every
# unrecorded date as missing at random. Pathways are taken from the final
# data, so the outcome of each case is assumed known. The reference is the
# retrospective fit to the full data in data-raw/ebola-benchmark.R.
#
# Environment variables:
#   CD_N      Number of cases (default 500), sampled within pathway.
#   CD_TRUNC  Date to cut the line list at (default 2014-09-15, near the peak
#             of onsets in these data).
#   CD_RT     "both" (default), "TRUE" or "FALSE": which fits to run.
#
# Run from the package root after data-raw/ebola-data.R:
#   Rscript data-raw/ebola-realtime.R
# Writes data-raw/cache/realtime-TRUE.rds and realtime-FALSE.rds.

source(file.path("data-raw", "ebola-model.R"))

n <- env_int("CD_N", 500L)
trunc <- as.Date(Sys.getenv("CD_TRUNC", "2014-09-15"))
which <- Sys.getenv("CD_RT", "both")

ebola <- readRDS(file.path(cache, "ebola-linelist.rds"))
for (e in events) ebola[[e]][ebola[[e]] > trunc] <- NA
ebola <- ebola[rowSums(!is.na(ebola[events])) > 0, ]
ebola <- sample_cases(ebola, n)

runs <- if (which == "both") c(TRUE, FALSE) else as.logical(which)
for (rt in runs) {
  data <- as_epidist_chronodist_model(
    ebola, cd_delays(),
    pathway = "pathway", obs_time = trunc, max_delay = 60, real_time = rt,
    id = "row_id"
  )
  start <- Sys.time()
  fit <- cd_epidist(
    data,
    chains = 2, cores = 1, warmup = 500, iter = 1000, seed = 20161208,
    refresh = 100
  )
  attr(fit, "cd_data") <- data
  attr(fit, "cd_runtime") <- as.numeric(
    difftime(Sys.time(), start, units = "secs")
  )
  attr(fit, "cd_trunc") <- trunc
  saveRDS(fit, file.path(cache, paste0("realtime-", rt, ".rds")))
}
