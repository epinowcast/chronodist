# Summarise the Ebola fits for the article.
#
# Run from the package root after data-raw/ebola-benchmark.R and
# data-raw/ebola-realtime.R:
#   Rscript data-raw/ebola-summarise.R
# Writes inst/extdata/ebola-results.rds, a list of small data frames.

source(file.path("data-raw", "ebola-model.R"))

cd <- readRDS(file.path(cache, "bench-chronodist.rds"))
cf <- readRDS(file.path(cache, "bench-chronofix.rds"))
rt <- list(
  "real time" = readRDS(file.path(cache, "realtime-TRUE.rds")),
  retrospective = readRDS(file.path(cache, "realtime-FALSE.rds"))
)
data <- attr(cd, "cd_data")

cd_d <- cd_draws(cd)
cf_d <- cf_draws(cf)

# Effective sample size per second of sampling for comparable quantities:
# each delay's mean by pathway and the error probability.
cd_time <- attr(cd, "cd_time")
cf_time <- attr(cf, "cf_time")
ess <- rbind(
  cbind(model = "chronodist", ess_table(cd_d), seconds = cd_time[["sample"]]),
  cbind(model = "chronofix", ess_table(cf_d), seconds = cf_time)
)
ess$bulk_per_s <- ess$ess_bulk / ess$seconds
ess$tail_per_s <- ess$ess_tail / ess$seconds

timing <- data.frame(stringsAsFactors = FALSE,
  model = c("chronodist", "chronofix"),
  compile = c(cd_time[["compile"]], 0),
  sample = c(cd_time[["sample"]], cf_time),
  chains = 4L,
  warmup = c(1000L, 2000L),
  draws_per_chain = c(
    brms::ndraws(cd) / brms::nchains(cd),
    max(cf_d$.iteration)
  ),
  divergent = c(attr(cd, "cd_divergent"), NA)
)

# Thinned draws for the figures.
set.seed(20161208)
keep <- function(d, n = 400) {
  ids <- sample(unique(d$.draw), min(n, length(unique(d$.draw))))
  return(d[d$.draw %in% ids, c(".draw", "delay", "pathway", "mean", "sd")])
}
draws <- rbind(
  cbind(model = "chronodist", fit = "full", keep(cd_d)),
  cbind(model = "chronofix", fit = "full", keep(cf_d)),
  do.call(rbind, lapply(names(rt), function(nm) {
    return(cbind(model = "chronodist", fit = nm, keep(cd_draws(rt[[nm]]))))
  }))
)

# Posterior probability that each recorded date is wrong.
dates <- chronodist_dates(cd, data, ndraws = 200)
dates <- dates[!is.na(dates$recorded), ]
cf_err <- apply(cf$augmented_data$error_indicators, c(1, 2), mean)
cf_mode <- apply(cf$augmented_data$estimated_dates, c(1, 2), function(x) {
  u <- unique(x)
  return(u[which.max(tabulate(match(x, u)))])
})
key <- cbind(as.character(dates$id), dates$event)
flags <- data.frame(stringsAsFactors = FALSE,
  id = dates$id, pathway = dates$pathway, event = dates$event,
  recorded = dates$recorded,
  p_error_cd = dates$p_error, p_error_cf = cf_err[key],
  estimate_cd = dates$estimate, estimate_cf = as.Date(cf_mode[key])
)

rt_data <- attr(rt[[1]], "cd_data")
meta <- list(
  n_all = nrow(readRDS(file.path(cache, "ebola-linelist.rds"))),
  n_cases = nrow(data),
  n_patterns = nrow(cd$data),
  max_delay = attr(data, "max_delay"),
  trunc = attr(rt[[1]], "cd_trunc"),
  rt_n_cases = nrow(rt_data),
  rt_runtime_min = vapply(rt, attr, numeric(1), "cd_runtime") / 60,
  chronodist_version = Sys.getenv(
    "CD_VERSION", as.character(utils::packageVersion("chronodist"))
  ),
  chronofix_version = as.character(utils::packageVersion("chronofix"))
)

out <- file.path("inst", "extdata", "ebola-results.rds")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
saveRDS(
  list(
    timing = timing, ess = ess, draws = draws, flags = flags, meta = meta
  ),
  out
)
message("Saved ", out)
print(timing)
print(ess)
