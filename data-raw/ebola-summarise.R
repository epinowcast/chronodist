# Summarise the Ebola fits for the articles.
#
# Run from the package root after data-raw/ebola-benchmark.R,
# data-raw/ebola-realtime.R and data-raw/ebola-covariate.R:
#   Rscript data-raw/ebola-summarise.R
# Writes vignettes/articles/ebola-results.rds for the comparison with
# chronofix and vignettes/articles/real-time-results.rds for the real-time
# article. Each is written only when its fits exist.

source(file.path("data-raw", "ebola-model.R"))

articles <- file.path("vignettes", "articles")

# Thinned draws for the figures.
keep <- function(d, n = 400) {
  ids <- sample(unique(d$.draw), min(n, length(unique(d$.draw))))
  return(d[d$.draw %in% ids, c(".draw", "delay", "pathway", "mean", "sd")])
}
set.seed(20161208)

# Comparison with chronofix -------------------------------------------------
cd_file <- file.path(cache, "bench-chronodist.rds")
curve_file <- file.path(cache, "bench-chronodist-curve.rds")
cf_file <- file.path(cache, "bench-chronofix.rds")
if (all(file.exists(c(cd_file, curve_file, cf_file)))) {
  cd <- readRDS(cd_file)
  curve <- readRDS(curve_file)
  cf <- readRDS(cf_file)
  data <- attr(cd, "cd_data")
  models <- c(
    "chronofix", "chronodist, chronofix settings",
    "chronodist, onset curve"
  )
  draws <- rbind(
    cbind(model = models[1], keep(cf_draws(cf))),
    cbind(model = models[2], keep(cd_draws(cd))),
    cbind(model = models[3], keep(cd_draws(curve)))
  )

  # Posterior probability that each recorded date is wrong, and the
  # estimate of every true date. chronodist with chronofix settings reports
  # the mode, as chronofix does. With the curve it reports the median.
  dates_cd <- chronodist_dates(cd, data, ndraws = 400, estimate = "mode")
  dates_curve <- chronodist_dates(
    curve, attr(curve, "cd_data"),
    ndraws = 400
  )
  ad <- cf$augmented_data
  cf_err <- apply(ad$error_indicators, c(1, 2), mean)
  # chronofix's estimate of a date is the mode of its daily draws.
  cf_est <- apply(floor(ad$estimated_dates), c(1, 2), function(x) {
    u <- unique(x)
    return(u[which.max(tabulate(match(x, u)))])
  })
  key <- cbind(as.character(dates_cd$id), dates_cd$event)
  m <- match(
    paste(dates_cd$id, dates_cd$event),
    paste(dates_curve$id, dates_curve$event)
  )
  dates <- data.frame(
    stringsAsFactors = FALSE,
    id = dates_cd$id, pathway = dates_cd$pathway, event = dates_cd$event,
    recorded = dates_cd$recorded,
    p_error_cf = cf_err[key], p_error_cd = dates_cd$p_error,
    p_error_curve = dates_curve$p_error[m],
    est_cf = as.Date(cf_est[key]), est_cd = dates_cd$estimate,
    est_curve = dates_curve$estimate[m]
  )
  flags <- dates[!is.na(dates$recorded), ]
  onsets <- dates[is.na(dates$recorded) & dates$event == "onset", ]

  # The fitted onset curve and the recorded onsets by week.
  root <- chronodist_root_draws(curve, ndraws = 200)
  sample <- readRDS(file.path(cache, "bench-sample.rds"))
  recorded_onsets <- sample$onset[!is.na(sample$onset)]

  meta <- list(
    n_all = nrow(readRDS(file.path(cache, "ebola-linelist.rds"))),
    n_cases = nrow(data),
    max_delay = attr(data, "max_delay"),
    models = models
  )
  saveRDS(
    list(
      draws = draws, flags = flags, onsets = onsets, root = root,
      recorded_onsets = recorded_onsets, meta = meta
    ),
    file.path(articles, "ebola-results.rds")
  )
}

# Real time ------------------------------------------------------------------
rt_files <- c(
  "real time" = "realtime-TRUE.rds",
  retrospective = "realtime-FALSE.rds",
  "final data" = "realtime-final.rds"
)
cov_files <- c(
  "real time" = "covariate-TRUE.rds", retrospective = "covariate-FALSE.rds"
)
if (all(file.exists(file.path(cache, c(rt_files, cov_files))))) {
  rt <- lapply(rt_files, function(f) readRDS(file.path(cache, f)))
  draws <- do.call(rbind, lapply(names(rt), function(nm) {
    return(cbind(fit = nm, keep(cd_draws(rt[[nm]]))))
  }))

  cov <- lapply(cov_files, function(f) readRDS(file.path(cache, f)))
  start <- attr(cov[[1]], "cd_week_start")
  # Mean onset to hospitalisation delay by week for hospitalised cases who
  # survived in Guinea, from 200 draws of each fit.
  week <- lapply(names(cov), function(nm) {
    fit <- cov[[nm]]
    ref <- fit$data[fit$data$pathway == "hospitalised-alive", ][1, ]
    weeks <- seq(min(fit$data$week), max(fit$data$week))
    nd <- ref[rep(1, length(weeks)), ]
    nd$week <- weeks
    nd$country <- factor("Guinea", levels = levels(fit$data$country))
    dd <- chronodist_delay_draws(fit, newdata = nd, ndraws = 200)
    dd <- dd[dd$delay == "onset to hospitalisation", ]
    return(data.frame(
      stringsAsFactors = FALSE,
      fit = nm, .draw = dd$.draw, week = start + 7 * weeks[dd$.row],
      mean = dd$mean
    ))
  })
  # Ratio of the mean delay in each country to that in Guinea.
  country <- tidybayes::gather_draws(
    cov[["real time"]], `b_muhosp_country.*`,
    regex = TRUE
  )
  country <- data.frame(
    stringsAsFactors = FALSE,
    .draw = country$.draw,
    country = sub("SierraLeone", "Sierra Leone", fixed = TRUE, sub(
      "b_muhosp_country", "", country$.variable,
      fixed = TRUE
    )),
    ratio = exp(country$.value)
  )

  # Divergent transitions of every fit.
  fits <- c(rt, stats::setNames(cov, paste(names(cov), "with covariates")))
  divergent <- do.call(rbind, lapply(names(fits), function(nm) {
    np <- brms::nuts_params(fits[[nm]], pars = "divergent__")
    return(data.frame(
      stringsAsFactors = FALSE,
      fit = nm, divergent = sum(np$Value), transitions = nrow(np)
    ))
  }))
  meta <- list(
    trunc = attr(rt[[1]], "cd_trunc"),
    n_cases = nrow(attr(rt[[1]], "cd_data")),
    max_delay = attr(attr(rt[[1]], "cd_data"), "max_delay"),
    divergent = divergent
  )
  saveRDS(
    list(
      draws = draws, week = do.call(rbind, week), country = country,
      meta = meta
    ),
    file.path(articles, "real-time-results.rds")
  )
}
