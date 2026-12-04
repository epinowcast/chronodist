# Benchmark the gradient of the chronodist likelihood.
#
# Simulates a real-time line list (400 individuals, three delays with
# hospitalisation as an inner node, D = 40), builds the brms model through
# epidist, and times repeated log density gradient evaluations with
# cmdstanr's model methods.
#
# Run from the package root with
#   Rscript dev/benchmark-likelihood.R [n_grad] [out.csv]
# The optional csv gets one row with the timings, labelled by git commit.
devtools::load_all(quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
n_grad <- if (length(args) >= 1) as.integer(args[1]) else 200L
out_csv <- if (length(args) >= 2) args[2] else NULL

set.seed(4)
delays <- chronodist_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  name = c("a", "oh", "hd")
)
sim <- simulate_chronodist(
  1000, delays,
  mean = c(4, 6, 10), sd = c(3, 4, 6),
  start = as.Date("2025-01-01"), end = as.Date("2025-04-01"),
  prop_missing = 0.2, prob_error = 0.05,
  obs_time = as.Date("2025-03-15")
)
ll <- sim$observed[seq_len(400), ]
data <- as_epidist_chronodist_model(ll, delays, max_delay = 40)

code <- epidist::epidist(
  data,
  formula = brms::bf(mu ~ 1), family = brms::lognormal(),
  fn = brms::make_stancode
)
sdata <- epidist::epidist(
  data,
  formula = brms::bf(mu ~ 1), family = brms::lognormal(),
  fn = brms::make_standata
)
mod <- cmdstanr::cmdstan_model(
  cmdstanr::write_stan_file(code),
  compile_model_methods = TRUE, force_recompile = FALSE
)
sdata <- unclass(sdata)
fit <- mod$sample(
  data = sdata, chains = 1, iter_warmup = 1, iter_sampling = 1,
  seed = 1, refresh = 0, show_messages = FALSE
)
fit$init_model_methods()
# Fixed unconstrained values so the log density can be compared across
# versions of the likelihood.
pars <- seq(-0.5, 0.5, length.out = length(fit$unconstrain_draws(
  draws = fit$draws(format = "draws_df"), format = "matrix"
)[1, ]))

lp <- fit$log_prob(pars)
invisible(fit$grad_log_prob(pars))
t0 <- proc.time()[["elapsed"]]
for (i in seq_len(n_grad)) fit$grad_log_prob(pars)
per_grad <- (proc.time()[["elapsed"]] - t0) / n_grad

commit <- system("git rev-parse --short HEAD", intern = TRUE)
res <- data.frame(
  commit = commit, rows = nrow(sdata$Y), individuals = nrow(ll),
  log_prob = round(lp, 6), ms_per_gradient = 1000 * per_grad,
  us_per_individual = 1e6 * per_grad / nrow(ll)
)
print(res)
if (!is.null(out_csv)) {
  utils::write.table(
    res, out_csv,
    sep = ",", row.names = FALSE,
    append = file.exists(out_csv), col.names = !file.exists(out_csv)
  )
}
