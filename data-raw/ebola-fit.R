# Fit chronodist to the West African Ebola line list.
#
# Mirrors the chronofix-analysis Ebola fit (src/ebola_fit/ebola_fit.R): four
# pathways (community or hospitalised, alive or dead), gamma delays and one
# error probability. chronofix fits a separate copy of each delay per group.
# Here each delay is shared across the pathways it applies to and its
# parameters vary by pathway through `~ 0 + pathway` style formulas, which
# gives the same per-pathway delays from one set of delay definitions.
# The fit is retrospective (`real_time = FALSE`) as in chronofix.
#
# Environment variables:
#   CD_N        Number of cases to fit, sampled within pathway (default all).
#   CD_CHAINS   Chains (default 4).
#   CD_ITER     Warmup and sampling iterations per chain (default 500 each).
#   CD_MAXDELAY Maximum delay in days (default 60).
#
# Run from the package root after data-raw/ebola-data.R:
#   Rscript data-raw/ebola-fit.R
# Writes data-raw/cache/ebola-chronodist-fit.rds and the sample of cases
# used, data-raw/cache/ebola-sample.rds, which data-raw/ebola-chronofix.R
# reuses.

library(chronodist)
library(brms)

# Workaround for #10: the aggregation step looks covariates up in
# `formula$allvars`, which a `brmsformula` does not have, so covariates used
# only in distributional parameter formulas are dropped. Give it a formula
# that carries them until the package is fixed.
local({
  ns <- asNamespace("chronodist")
  method <- get("epidist_transform_data_model.epidist_chronodist_model", ns)
  if (any(grepl("formula$allvars", deparse(method), fixed = TRUE))) {
    patched <- function(data, family, formula, ...) {
      vars <- unique(c(
        all.vars(formula$formula), unlist(lapply(formula$pforms, all.vars))
      ))
      formula$allvars <- stats::as.formula(
        paste("~", paste(c("1", vars), collapse = " + "))
      )
      method(data, family, formula, ...)
    }
    registerS3method(
      "epidist_transform_data_model", "epidist_chronodist_model", patched,
      envir = asNamespace("epidist")
    )
  }
})

env_int <- function(x, default) {
  v <- Sys.getenv(x)
  if (nzchar(v)) as.integer(v) else default
}
cache <- file.path("data-raw", "cache")
ebola <- readRDS(file.path(cache, "ebola-linelist.rds"))
n <- env_int("CD_N", nrow(ebola))
chains <- env_int("CD_CHAINS", 4L)
iter <- env_int("CD_ITER", 500L)
max_delay <- env_int("CD_MAXDELAY", 60L)

# Sample within pathway so every pathway keeps its share of cases.
set.seed(20161208)
if (n < nrow(ebola)) {
  idx <- unlist(lapply(split(seq_len(nrow(ebola)), ebola$pathway), function(i) {
    i[sample.int(length(i), max(1L, round(n * length(i) / nrow(ebola))))]
  }))
  ebola <- ebola[sort(idx), ]
}
rownames(ebola) <- NULL
saveRDS(ebola, file.path(cache, "ebola-sample.rds"))

hosp <- c("hospitalised-alive", "hospitalised-dead")
delays <- chronodist_delays(
  from = c("onset", "onset", "hospitalisation", "onset"),
  to = c("case_report", "hospitalisation", "outcome_report", "outcome_report"),
  pathway = list(
    c("community-alive", "community-dead", hosp), hosp, hosp,
    "community-dead"
  ),
  family = "gamma",
  name = c("report", "hosp", "outcome", "death")
)

data <- as_epidist_chronodist_model(
  ebola, delays,
  pathway = "pathway", max_delay = max_delay, real_time = FALSE,
  id = "row_id"
)

# Onset to report varies over all four pathways. The hospital delays only
# apply to hospitalised cases, so they vary by outcome, which within those
# pathways is the pathway. Community deaths have one onset to outcome delay.
formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1
)

# Weakly informative priors on the log mean (median around 7 days) and log
# shape of each delay, in place of the flat default for `0 + x` terms.
prior <- c(
  prior(normal(2, 1), class = "b"),
  prior(normal(1, 1), class = "b", dpar = "shape"),
  prior(normal(2, 1), class = "b", dpar = "muhosp"),
  prior(normal(1, 1), class = "b", dpar = "shapehosp"),
  prior(normal(2, 1), class = "b", dpar = "muoutcome"),
  prior(normal(1, 1), class = "b", dpar = "shapeoutcome")
)

start <- Sys.time()
fit <- epidist::epidist(
  data = data,
  formula = formula,
  family = Gamma(link = "log"),
  prior = prior,
  backend = "cmdstanr",
  chains = chains,
  cores = chains,
  iter = 2 * iter,
  warmup = iter,
  seed = 20161208,
  refresh = 50
)
runtime <- as.numeric(difftime(Sys.time(), start, units = "secs"))
message("Fit took ", round(runtime / 60, 1), " minutes.")
attr(fit, "cd_runtime") <- runtime
attr(fit, "cd_data") <- data
saveRDS(fit, file.path(cache, "ebola-chronodist-fit.rds"))
