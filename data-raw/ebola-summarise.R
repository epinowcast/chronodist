# Summarise the Ebola fits for the articles.
#
# Run from the package root after data-raw/ebola-benchmark.R:
#   Rscript data-raw/ebola-summarise.R
# Writes vignettes/articles/ebola-results.rds for the comparison with
# chronofix, when its fits exist.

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
cf_file <- file.path(cache, "bench-chronofix.rds")
if (file.exists(cd_file) && file.exists(cf_file)) {
  cd <- readRDS(cd_file)
  cf <- readRDS(cf_file)
  data <- attr(cd, "cd_data")
  draws <- rbind(
    cbind(model = "chronodist", fit = "full", keep(cd_draws(cd))),
    cbind(model = "chronofix", fit = "full", keep(cf_draws(cf)))
  )

  # Posterior probability that each recorded date is wrong.
  dates <- chronodist_dates(cd, data, ndraws = 200)
  dates <- dates[!is.na(dates$recorded), ]
  cf_err <- apply(cf$augmented_data$error_indicators, c(1, 2), mean)
  key <- cbind(as.character(dates$id), dates$event)
  flags <- data.frame(
    stringsAsFactors = FALSE,
    id = dates$id, pathway = dates$pathway, event = dates$event,
    recorded = dates$recorded,
    p_error_cd = dates$p_error, p_error_cf = cf_err[key]
  )

  meta <- list(
    n_all = nrow(readRDS(file.path(cache, "ebola-linelist.rds"))),
    n_cases = nrow(data),
    max_delay = attr(data, "max_delay")
  )
  saveRDS(
    list(draws = draws, flags = flags, meta = meta),
    file.path(articles, "ebola-results.rds")
  )
}
