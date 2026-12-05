# Let the onset to hospitalisation delay vary over the epidemic.
#
# Refits the cases of data-raw/ebola-benchmark.R retrospectively with a
# period of each case's first recorded date as a covariate on
# the log mean of the onset to hospitalisation delay.
#
# Run from the package root after data-raw/ebola-benchmark.R:
#   Rscript data-raw/ebola-covariate.R
# Writes data-raw/cache/covariate.rds.

source(file.path("data-raw", "ebola-model.R"))

ebola <- readRDS(file.path(cache, "bench-sample.rds"))
first <- do.call(pmin, c(unname(as.list(ebola[events])), na.rm = TRUE))
# Few cases fall before July 2014 or in 2015, so those quarters are pooled.
# The reference period is the third quarter of 2014.
ebola$period <- cut(
  first,
  as.Date(c(
    "2013-01-01", "2014-07-01", "2014-10-01", "2015-01-01",
    "2016-01-01"
  )),
  labels = c("Before Jul 2014", "Jul-Sep 2014", "Oct-Dec 2014", "2015"),
  right = FALSE
)
ebola$period <- stats::relevel(ebola$period, ref = "Jul-Sep 2014")

data <- as_epidist_chronodist_model(
  ebola, cd_delays(),
  pathway = "pathway", max_delay = 60, type = "retrospective",
  id = "row_id"
)
formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome + period, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1
)
# The period terms are contrasts with the reference period, so they get a
# prior centred on no change rather than the prior on the log mean.
# brms names the coefficients after the levels with spaces dropped and
# hyphens written as M.
period_coefs <- c("periodBeforeJul2014", "periodOctMDec2014", "period2015")
period_prior <- do.call(c, lapply(period_coefs, function(coef) {
  return(prior_string(
    "normal(0, 0.5)",
    class = "b", dpar = "muhosp", coef = coef
  ))
}))
start <- Sys.time()
fit <- cd_epidist(
  data, formula,
  prior = c(cd_prior(), period_prior),
  chains = 2, cores = 1, warmup = 500, iter = 1000, seed = 20161208,
  refresh = 100
)
attr(fit, "cd_data") <- data
attr(fit, "cd_runtime") <- as.numeric(
  difftime(Sys.time(), start, units = "secs")
)
saveRDS(fit, file.path(cache, "covariate.rds"))
