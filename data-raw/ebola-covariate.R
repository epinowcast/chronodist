# Let the onset to hospitalisation delay vary over time and by country in
# the line list as it stood partway through the epidemic.
#
# Uses the cut line list and cases of data-raw/ebola-realtime.R. The log mean
# of the onset to hospitalisation delay gets a smooth over the week of each
# case's first recorded date and an effect for each country, as in the
# epidist Ebola vignette. The same model is fitted in real time (`obs_time`
# set to the cut) and retrospectively (`obs_time = NULL`).
#
# Environment variables:
#   CD_N      Number of cases (default 500), sampled within pathway.
#   CD_TRUNC  Date to cut the line list at (default 2014-09-15).
#   CD_CHAINS Number of chains (default 1), run one after another.
#
# Run from the package root after data-raw/ebola-data.R:
#   Rscript data-raw/ebola-covariate.R
# Writes data-raw/cache/covariate-TRUE.rds and covariate-FALSE.rds.

source(file.path("data-raw", "ebola-model.R"))

n <- env_int("CD_N", 500L)
trunc <- as.Date(Sys.getenv("CD_TRUNC", "2014-09-15"))

ebola <- readRDS(file.path(cache, "ebola-linelist.rds"))
for (e in events) ebola[[e]][ebola[[e]] > trunc] <- NA
ebola <- ebola[rowSums(!is.na(ebola[events])) > 0, ]
ebola <- sample_cases(ebola, n)
first <- do.call(pmin, c(unname(as.list(ebola[events])), na.rm = TRUE))
start <- min(first)
ebola$week <- as.numeric(first - start) %/% 7
ebola$country <- factor(ebola$country)

formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome + country + s(week, k = 5), shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1
)
# The country terms are contrasts with Guinea, so they get a prior centred
# on no change rather than the prior on the log mean.
country_prior <- do.call(c, lapply(
  paste0("country", gsub(" ", "", levels(ebola$country)[-1], fixed = TRUE)),
  function(coef) {
    return(prior_string(
      "normal(0, 0.5)",
      class = "b", dpar = "muhosp", coef = coef
    ))
  }
))

for (rt in c(TRUE, FALSE)) {
  data <- as_epidist_chronodist_model(
    ebola, cd_delays(),
    pathway = "pathway", obs_time = if (rt) trunc,
    max_delay = 60, id = "row_id"
  )
  t0 <- Sys.time()
  fit <- cd_epidist(
    data, formula,
    prior = c(cd_prior(), country_prior),
    chains = env_int("CD_CHAINS", 1L), cores = 1, warmup = 500,
    iter = 1000, seed = 20161208, refresh = 100
  )
  attr(fit, "cd_data") <- data
  attr(fit, "cd_runtime") <- as.numeric(
    difftime(Sys.time(), t0, units = "secs")
  )
  attr(fit, "cd_trunc") <- trunc
  attr(fit, "cd_week_start") <- start
  saveRDS(fit, file.path(cache, paste0("covariate-", rt, ".rds")))
}
