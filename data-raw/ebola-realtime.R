# Fit chronodist to the Ebola line list as it would have looked partway
# through the epidemic.
#
# The line list is cut at CD_TRUNC: cases with no date recorded by then are
# dropped and later dates are removed. The same cases are fitted in real time
# (`type = "real_time"`), which accounts for events that have not happened yet,
# in real time with a missingness probability per event
# (`pmiss_by_event = TRUE`, which needs a chronodist that has it), and
# retrospectively (`type = "retrospective"`), which treats every unrecorded
# date as missing at random. Pathways are taken from the final
# data, so the outcome of each case is assumed known. The reference is a
# retrospective fit to the final data of the same cases, with every date
# recorded after the cut put back.
#
# Environment variables:
#   CD_N      Number of cases (default 500), sampled within pathway.
#   CD_TRUNC  Date to cut the line list at (default 2014-09-15, near the peak
#             of onsets in these data).
#   CD_RT     "all" (default), "TRUE", "event", "FALSE" or "final": which
#             fits to run.
#
# Run from the package root after data-raw/ebola-data.R:
#   Rscript data-raw/ebola-realtime.R
# Writes data-raw/cache/realtime-<fit>.rds for each fit.

source(file.path("data-raw", "ebola-model.R"))

n <- env_int("CD_N", 500L)
trunc <- as.Date(Sys.getenv("CD_TRUNC", "2014-09-15"))
which <- Sys.getenv("CD_RT", "all")

final <- readRDS(file.path(cache, "ebola-linelist.rds"))
ebola <- final
for (e in events) ebola[[e]][ebola[[e]] > trunc] <- NA
ebola <- ebola[rowSums(!is.na(ebola[events])) > 0, ]
ebola <- sample_cases(ebola, n)
final <- final[match(ebola$row_id, final$row_id), ]

runs <- if (which == "all") c("TRUE", "event", "FALSE", "final") else which
for (rt in runs) {
  data <- if (rt == "final") {
    as_epidist_chronodist_model(
      final, cd_delays(),
      pathway = "pathway", max_delay = 60, type = "retrospective",
      id = "row_id"
    )
  } else if (rt == "event") {
    as_epidist_chronodist_model(
      ebola, cd_delays(),
      pathway = "pathway", obs_time = trunc, max_delay = 60,
      pmiss_by_event = TRUE, id = "row_id"
    )
  } else {
    as_epidist_chronodist_model(
      ebola, cd_delays(),
      pathway = "pathway", obs_time = trunc, max_delay = 60,
      type = if (as.logical(rt)) "real_time" else "retrospective",
      id = "row_id"
    )
  }
  start <- Sys.time()
  fit <- cd_epidist(
    data,
    chains = env_int("CD_CHAINS", 2L), cores = 1, warmup = 500, iter = 1000,
    seed = 20161208,
    refresh = 100
  )
  attr(fit, "cd_data") <- data
  attr(fit, "cd_runtime") <- as.numeric(
    difftime(Sys.time(), start, units = "secs")
  )
  attr(fit, "cd_trunc") <- trunc
  saveRDS(fit, file.path(cache, paste0("realtime-", rt, ".rds")))
}
