# Summarise the chronodist and chronofix Ebola fits for the comparison
# article.
#
# Run from the package root after data-raw/ebola-fit.R and
# data-raw/ebola-chronofix.R:
#   Rscript data-raw/ebola-summarise.R
# Writes inst/extdata/ebola-comparison.rds, a list of small data frames.
# Paths can be changed with CD_FIT, CF_SAMPLES and CD_OUT.

library(chronodist)

env_chr <- function(x, default) {
  v <- Sys.getenv(x)
  if (nzchar(v)) v else default
}
cache <- file.path("data-raw", "cache")
fit <- readRDS(env_chr("CD_FIT", file.path(cache, "ebola-chronodist-fit.rds")))
cf <- readRDS(
  env_chr("CF_SAMPLES", file.path(cache, "ebola-chronofix-samples.rds"))
)
out_file <- env_chr(
  "CD_OUT", file.path("inst", "extdata", "ebola-comparison.rds")
)
data <- attr(fit, "cd_data")
probs <- c(0.025, 0.5, 0.975)

# Summaries of each delay's mean, standard deviation, median and 95th
# percentile. Both packages use gamma delays, so these follow from the mean
# and shape.
gamma_stats <- function(mean, shape) {
  rate <- shape / mean
  data.frame(
    mean = mean, sd = mean / sqrt(shape),
    median = stats::qgamma(0.5, shape, rate),
    q95 = stats::qgamma(0.95, shape, rate)
  )
}
summarise <- function(draws, by, vars) {
  groups <- split(draws, draws[by], drop = TRUE)
  out <- lapply(groups, function(d) {
    do.call(rbind, lapply(vars, function(v) {
      qs <- stats::quantile(d[[v]], probs, names = FALSE)
      cbind(
        d[1, by, drop = FALSE],
        data.frame(stat = v, q2.5 = qs[1], q50 = qs[2], q97.5 = qs[3])
      )
    }))
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}
stats_vars <- c("mean", "sd", "median", "q95")

# chronodist: evaluate each delay at one row per pathway.
delays <- attr(data, "delays")
st <- attr(data, "structure")
rows <- fit$data[match(st$pathways, st$pathways[fit$data$cd_pathway]), ]
dd <- chronodist_delay_draws(fit, newdata = rows)
dd$pathway <- st$pathways[rows$cd_pathway[dd$.row]]
k <- match(dd$delay, paste(delays$from, "to", delays$to))
applies <- mapply(function(k, p) p %in% delays$pathway[[k]], k, dd$pathway)
dd <- dd[applies, ]
dd <- cbind(
  dd[c(".draw", "delay", "pathway")],
  gamma_stats(dd$mean, (dd$mean / dd$sd)^2)
)
cd_delays <- summarise(dd, c("delay", "pathway"), stats_vars)
cd_delays$model <- "chronodist"

# chronofix: one copy of each delay per group.
pars <- t(cf$pars)
dm <- cf$delay_map
cf_draws <- do.call(rbind, lapply(seq_len(nrow(dm)), function(i) {
  cbind(
    data.frame(
      .draw = seq_len(nrow(pars)),
      delay = paste(dm$from[i], "to", dm$to[i]), pathway = dm$group[i]
    ),
    gamma_stats(
      pars[, paste0("delay", i, "_mean")], pars[, paste0("delay", i, "_shape")]
    )
  )
}))
cf_delays <- summarise(cf_draws, c("delay", "pathway"), stats_vars)
cf_delays$model <- "chronofix"
delay_summary <- rbind(cd_delays, cf_delays)

# Error probability.
pe <- chronodist_prob_draws(fit)
perror <- rbind(
  data.frame(model = "chronodist", t(stats::quantile(pe$perror, probs))),
  data.frame(
    model = "chronofix", t(stats::quantile(pars[, "prob_error"], probs))
  )
)
names(perror) <- c("model", "q2.5", "q50", "q97.5")

# Posterior probability that each recorded date is wrong.
set.seed(20161208)
dates <- chronodist_dates(fit, data, ndraws = 200)
dates <- dates[!is.na(dates$recorded), ]
cf_err <- apply(cf$augmented_data$error_indicators, c(1, 2), mean)
cf_est <- cf$augmented_data$estimated_dates
cf_mode <- apply(cf_est, c(1, 2), function(x) {
  u <- unique(x)
  u[which.max(tabulate(match(x, u)))]
})
key <- cbind(as.character(dates$id), dates$event)
flags <- data.frame(
  id = dates$id, pathway = dates$pathway, event = dates$event,
  recorded = dates$recorded,
  p_error_cd = dates$p_error,
  p_error_cf = cf_err[key],
  estimate_cd = dates$estimate,
  estimate_cf = as.Date(cf_mode[key])
)

# Run times and convergence diagnostics. chronofix stores draws chain by
# chain.
n_chain <- max(attr(cf, "chain"))
cf_array <- posterior::as_draws_array(array(
  pars, c(nrow(pars) / n_chain, n_chain, ncol(pars)),
  dimnames = list(NULL, NULL, colnames(pars))
))
np <- brms::nuts_params(fit)
meta <- list(
  n_cases = nrow(data),
  n_patterns = nrow(fit$data),
  n_all = 7439L,
  max_delay = attr(data, "max_delay"),
  cd_runtime_min = attr(fit, "cd_runtime") / 60,
  cf_runtime_min = attr(cf, "cf_runtime") / 60,
  cd_chains = fit$fit@sim$chains,
  cd_iter = fit$fit@sim$iter,
  cd_warmup = fit$fit@sim$warmup,
  cd_rhat_max = max(brms::rhat(fit), na.rm = TRUE),
  cd_ess_bulk_min = min(posterior::summarise_draws(
    posterior::as_draws_df(fit), "ess_bulk"
  )$ess_bulk, na.rm = TRUE),
  cd_divergent = sum(np$Value[np$Parameter == "divergent__"]),
  cf_draws = nrow(pars),
  cf_rhat_max = max(posterior::summarise_draws(cf_array, "rhat")$rhat,
    na.rm = TRUE
  )
)

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
saveRDS(
  list(delays = delay_summary, perror = perror, flags = flags, meta = meta),
  out_file
)
message("Saved ", out_file)
str(meta)
