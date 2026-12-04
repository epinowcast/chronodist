# Summarise the Ebola fits for the article.
#
# Run from the package root after data-raw/ebola-benchmark.R and
# data-raw/ebola-realtime.R:
#   Rscript data-raw/ebola-summarise.R
# Writes vignettes/articles/ebola-results.rds, a list of small data frames.

source(file.path("data-raw", "ebola-model.R"))

cd <- readRDS(file.path(cache, "bench-chronodist.rds"))
cf <- readRDS(file.path(cache, "bench-chronofix.rds"))
rt_files <- c(
  "real time" = "realtime-TRUE.rds",
  "real time, missingness by event" = "realtime-event.rds",
  retrospective = "realtime-FALSE.rds",
  "final data" = "realtime-final.rds"
)
rt_files <- rt_files[file.exists(file.path(cache, rt_files))]
rt <- lapply(rt_files, function(f) readRDS(file.path(cache, f)))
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
d30_file <- file.path(cache, "bench-chronodist-D30.rds")
d30 <- NULL
if (file.exists(d30_file)) {
  d30 <- readRDS(d30_file)
  ess <- rbind(ess, cbind(
    model = "chronodist, D = 30, one chain", ess_table(cd_draws(d30)),
    seconds = attr(d30, "cd_time")[["sample"]]
  ))
}
ess$bulk_per_s <- ess$ess_bulk / ess$seconds
ess$tail_per_s <- ess$ess_tail / ess$seconds

timing <- data.frame(
  stringsAsFactors = FALSE,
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

# Sampler diagnostics of the chronodist fits.
nuts <- function(fit) {
  np <- brms::nuts_params(fit)
  val <- function(p) np$Value[np$Parameter == p]
  return(data.frame(
    stringsAsFactors = FALSE,
    leapfrog_mean = mean(val("n_leapfrog__")),
    leapfrog_max = max(val("n_leapfrog__")),
    treedepth_max = max(val("treedepth__")),
    stepsize_mean = mean(unique(val("stepsize__")))
  ))
}
sampler <- cbind(model = "chronodist", nuts(cd))
if (!is.null(d30)) {
  lf <- attr(d30, "cd_leapfrog")
  sampler <- rbind(sampler, cbind(
    model = "chronodist, D = 30, one chain", nuts(d30)
  ))
  sampler$ms_per_gradient <- c(
    NA, 1000 * attr(d30, "cd_time")[["sample"]] / lf[["total"]]
  )
}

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
flags <- data.frame(
  stringsAsFactors = FALSE,
  id = dates$id, pathway = dates$pathway, event = dates$event,
  recorded = dates$recorded,
  p_error_cd = dates$p_error, p_error_cf = cf_err[key],
  estimate_cd = dates$estimate, estimate_cf = as.Date(cf_mode[key])
)

# Ratio of the mean onset to hospitalisation delay in each period to that in
# July to September 2014.
cov_file <- file.path(cache, "covariate.rds")
covariate <- NULL
if (file.exists(cov_file)) {
  cov_fit <- readRDS(cov_file)
  covariate <- tidybayes::gather_draws(
    cov_fit, `b_muhosp_period.*`,
    regex = TRUE
  )
  covariate <- data.frame(
    stringsAsFactors = FALSE,
    .draw = covariate$.draw,
    period = sub("b_muhosp_period", "", covariate$.variable, fixed = TRUE),
    ratio = exp(covariate$.value)
  )
  covariate$period <- c(
    BeforeJul2014 = "Before Jul 2014", OctMDec2014 = "Oct-Dec 2014",
    `2015` = "2015"
  )[covariate$period]
}

# Recorded delays in the benchmark cases, to show how many exceed the
# maximum delay.
bench <- readRDS(file.path(cache, "bench-sample.rds"))
gap <- function(a, b) as.numeric(bench[[b]] - bench[[a]])
recorded_delays <- c(
  gap("onset", "case_report"), gap("onset", "hospitalisation"),
  gap("hospitalisation", "outcome_report"),
  gap("onset", "outcome_report")[bench$pathway == "community-dead"]
)
recorded_delays <- recorded_delays[!is.na(recorded_delays)]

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
  rt_n_patterns = nrow(rt[[1]]$data),
  n_delays = length(recorded_delays),
  n_delays_30 = sum(recorded_delays >= 30),
  n_delays_60 = sum(recorded_delays >= 60),
  chronofix_version = as.character(utils::packageVersion("chronofix"))
)

out <- file.path("vignettes", "articles", "ebola-results.rds")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
saveRDS(
  list(
    timing = timing, ess = ess, draws = draws, flags = flags,
    covariate = covariate, sampler = sampler, meta = meta
  ),
  out
)
message("Saved ", out)
print(timing)
print(ess)
