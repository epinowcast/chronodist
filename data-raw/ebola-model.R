# Shared set-up for the Ebola scripts: the chronodist model, the chronofix
# model of chronofix-analysis (src/ebola_fit/ebola_fit.R, commit 3c1317d) and
# helpers to sample cases and extract comparable draws.
#
# Sourced by data-raw/ebola-benchmark.R and data-raw/ebola-realtime.R.

library(chronodist)
library(brms)

# The aggregation step of the installed chronodist may look covariates up in
# `formula$allvars`, which a `brmsformula` does not have, so covariates used
# only in distributional parameter formulas would be dropped. Give it a
# formula that carries them. The patch does nothing once the package finds
# covariates itself.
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
      return(method(data, family, formula, ...))
    }
    registerS3method(
      "epidist_transform_data_model", "epidist_chronodist_model", patched,
      envir = asNamespace("epidist")
    )
  }
})

cache <- file.path("data-raw", "cache")
events <- c("onset", "case_report", "hospitalisation", "outcome_report")
hosp <- c("hospitalised-alive", "hospitalised-dead")

env_int <- function(x, default) {
  v <- Sys.getenv(x)
  return(if (nzchar(v)) as.integer(v) else default)
}

# Sample within pathway so every pathway keeps its share of cases.
sample_cases <- function(ebola, n, seed = 20161208) {
  set.seed(seed)
  if (n < nrow(ebola)) {
    by_path <- split(seq_len(nrow(ebola)), ebola$pathway)
    idx <- unlist(lapply(by_path, function(i) {
      size <- max(1L, round(n * length(i) / nrow(ebola)))
      return(i[sample.int(length(i), size)])
    }))
    ebola <- ebola[sort(idx), ]
  }
  rownames(ebola) <- NULL
  return(ebola)
}

# One definition per delay, shared across the pathways it applies to.
cd_delays <- function() {
  return(chronodist_delays(
    from = c("onset", "onset", "hospitalisation", "onset"),
    to = c(
      "case_report", "hospitalisation", "outcome_report", "outcome_report"
    ),
    pathway = list(
      c("community-alive", "community-dead", hosp), hosp, hosp,
      "community-dead"
    ),
    family = "gamma",
    name = c("report", "hosp", "outcome", "death")
  ))
}

# Onset to report varies over all four pathways. The hospital delays only
# apply to hospitalised cases, so they vary by outcome, which within those
# pathways is the pathway. Community deaths have one onset to outcome delay.
cd_formula <- function() {
  return(bf(
    mu ~ 0 + pathway, shape ~ 0 + pathway,
    muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
    muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
    mudeath ~ 1, shapedeath ~ 1,
    perror ~ 1
  ))
}

# `0 + x` terms get flat priors by default, so give each delay's log mean
# (median around 7 days) and log shape a weakly informative one.
cd_prior <- function() {
  return(c(
    prior(normal(2, 1), class = "b"),
    prior(normal(1, 1), class = "b", dpar = "shape"),
    prior(normal(2, 1), class = "b", dpar = "muhosp"),
    prior(normal(1, 1), class = "b", dpar = "shapehosp"),
    prior(normal(2, 1), class = "b", dpar = "muoutcome"),
    prior(normal(1, 1), class = "b", dpar = "shapeoutcome")
  ))
}

cd_epidist <- function(data, formula = cd_formula(), prior = cd_prior(),
                       ...) {
  return(epidist::epidist(
    data = data, formula = formula, family = Gamma(link = "log"),
    prior = prior, backend = "cmdstanr", ...
  ))
}

# Fit through cmdstanr directly so compilation and sampling are timed
# separately, then hand the draws back to brms for post-processing.
cd_fit_timed <- function(data, chains, warmup, sampling, seed,
                         formula = cd_formula()) {
  code <- cd_epidist(data, formula, fn = brms::make_stancode)
  standata <- cd_epidist(data, formula, fn = brms::make_standata)
  t0 <- Sys.time()
  model <- cmdstanr::cmdstan_model(
    cmdstanr::write_stan_file(code),
    force_recompile = TRUE
  )
  compile <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  t0 <- Sys.time()
  cfit <- model$sample(
    data = unclass(standata), chains = chains, parallel_chains = 1,
    iter_warmup = warmup, iter_sampling = sampling, seed = seed,
    refresh = 100, save_warmup = TRUE
  )
  sampling_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  fit <- cd_epidist(data, formula, empty = TRUE)
  fit$fit <- brms::read_csv_as_stanfit(cfit$output_files(), model = model)
  fit <- brms::rename_pars(fit)
  attr(fit, "cd_data") <- data
  attr(fit, "cd_time") <- c(
    compile = compile, sample = sampling_s,
    chains = sum(cfit$time()$chains$total)
  )
  attr(fit, "cd_divergent") <- sum(cfit$diagnostic_summary()$num_divergent)
  # Leapfrog steps over warmup and sampling give the time per gradient.
  sdiag <- posterior::as_draws_df(
    cfit$sampler_diagnostics(inc_warmup = TRUE)
  )
  post <- sdiag$.iteration > warmup
  attr(fit, "cd_leapfrog") <- c(
    total = sum(sdiag$n_leapfrog__),
    warmup_mean = mean(sdiag$n_leapfrog__[!post]),
    sampling_mean = mean(sdiag$n_leapfrog__[post]),
    max = max(sdiag$n_leapfrog__[post]),
    treedepth_max = max(sdiag$treedepth__[post])
  )
  attr(fit, "cd_chain_time") <- cfit$time()$chains
  return(fit)
}

# chronofix-analysis's group-specific copy of each delay.
cf_delay_map <- function() {
  return(data.frame(
    stringsAsFactors = FALSE,
    from = c(
      "onset", "onset", "onset", "onset", "onset", "onset",
      "hospitalisation", "onset", "hospitalisation"
    ),
    to = c(
      "case_report", "case_report", "case_report", "case_report",
      "outcome_report", "hospitalisation",
      "outcome_report", "hospitalisation", "outcome_report"
    ),
    group = c(
      "community-alive", "community-dead", hosp[1], hosp[2],
      "community-dead", hosp[1], hosp[1], hosp[2], hosp[2]
    ),
    distribution = "gamma"
  ))
}

cf_fit_timed <- function(ebola, steps, burnin, thin, chains, seed) {
  cf_data <- data.frame(
    stringsAsFactors = FALSE,
    row_id = ebola$row_id, group = ebola$pathway
  )
  for (e in events) cf_data[[e]] <- format(ebola[[e]])
  cf_data[events][cf_data[events] == "NA"] <- NA
  cf_data <- chronofix::chronofix_prepare_data(cf_data, id = "row_id")
  control <- chronofix::chronofix_mcmc_control(
    n_steps = steps, burnin = burnin, thinning_factor = thin,
    n_chains = chains, parallel = FALSE, date_buffer = 15
  )
  hyper <- chronofix::chronofix_hyperparameters(
    gamma_shape_prior_shape = 1, gamma_shape_prior_rate = 0.1,
    gamma_mean_prior_shape = 2, gamma_mean_prior_scale = 10
  )
  set.seed(seed)
  t0 <- Sys.time()
  samples <- chronofix::chronofix_mcmc(
    cf_data, cf_delay_map(), hyper,
    control = control
  )
  attr(samples, "cf_time") <- as.numeric(
    difftime(Sys.time(), t0, units = "secs")
  )
  return(samples)
}

# Draws of each delay's mean, standard deviation and the error probability,
# by chain, in one long format for both packages.
cd_draws <- function(fit) {
  fit_data <- attr(fit, "cd_data")
  delays <- attr(fit_data, "delays")
  st <- attr(fit_data, "structure")
  rows <- fit$data[match(st$pathways, st$pathways[fit$data$cd_pathway]), ]
  dd <- chronodist_delay_draws(fit, newdata = rows)
  dd$pathway <- st$pathways[rows$cd_pathway[dd$.row]]
  k <- match(dd$delay, paste(delays$from, "to", delays$to))
  applies <- mapply(function(k, p) p %in% delays$pathway[[k]], k, dd$pathway)
  dd <- dd[applies, ]
  n_chain <- brms::nchains(fit)
  per_chain <- brms::ndraws(fit) / n_chain
  pe <- tidybayes::spread_draws(fit, b_perror_Intercept)
  out <- rbind(
    data.frame(
      stringsAsFactors = FALSE,
      .draw = dd$.draw, delay = dd$delay, pathway = dd$pathway,
      mean = dd$mean, sd = dd$sd
    ),
    data.frame(
      stringsAsFactors = FALSE,
      .draw = pe$.draw, delay = "error probability", pathway = "all",
      mean = stats::plogis(pe$b_perror_Intercept), sd = NA_real_
    )
  )
  out$.chain <- (out$.draw - 1L) %/% per_chain + 1L
  out$.iteration <- (out$.draw - 1L) %% per_chain + 1L
  return(out)
}

cf_draws <- function(samples) {
  pars <- t(samples$pars)
  chain <- attr(samples, "chain")
  iteration <- stats::ave(chain, chain, FUN = seq_along)
  dm <- samples$delay_map
  out <- lapply(seq_len(nrow(dm)), function(i) {
    m <- pars[, paste0("delay", i, "_mean")]
    shape <- pars[, paste0("delay", i, "_shape")]
    return(data.frame(
      stringsAsFactors = FALSE,
      .draw = seq_len(nrow(pars)), delay = paste(dm$from[i], "to", dm$to[i]),
      pathway = dm$group[i], mean = m, sd = m / sqrt(shape)
    ))
  })
  out <- rbind(do.call(rbind, out), data.frame(
    stringsAsFactors = FALSE,
    .draw = seq_len(nrow(pars)), delay = "error probability",
    pathway = "all", mean = pars[, "prob_error"], sd = NA_real_
  ))
  out$.chain <- chain[out$.draw]
  out$.iteration <- iteration[out$.draw]
  return(out)
}

# Bulk and tail ESS of each quantity from its iteration by chain matrix.
# `what` picks the summaries, the mean and optionally the sd of each delay.
ess_table <- function(draws, what = "mean") {
  groups <- split(draws, draws[c("delay", "pathway")], drop = TRUE)
  out <- lapply(groups, function(d) {
    rows <- lapply(what, function(w) {
      x <- d[[w]][order(d$.chain, d$.iteration)]
      if (all(is.na(x))) {
        return(NULL)
      }
      m <- matrix(x, ncol = length(unique(d$.chain)))
      return(data.frame(
        stringsAsFactors = FALSE,
        delay = d$delay[1], pathway = d$pathway[1], quantity = w,
        ess_bulk = posterior::ess_bulk(m), ess_tail = posterior::ess_tail(m),
        rhat = posterior::rhat(m)
      ))
    })
    return(do.call(rbind, rows))
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  return(out)
}

# ESS per second of one fit: the smallest bulk ESS over every delay's mean
# and sd and the error probability, over warm-up and sampling time.
ess_per_second <- function(model, draws, warmup_s, sampling_s, iterations,
                           gradients = NA_real_) {
  ess <- ess_table(draws, what = c("mean", "sd"))
  low <- ess[which.min(ess$ess_bulk), ]
  return(data.frame(
    stringsAsFactors = FALSE,
    model = model, iterations = iterations, warmup_s = warmup_s,
    sampling_s = sampling_s, min_ess_bulk = low$ess_bulk,
    min_ess_quantity = paste(low$delay, low$pathway, low$quantity),
    median_ess_bulk = stats::median(ess$ess_bulk),
    ess_per_s = low$ess_bulk / sampling_s,
    ess_per_s_total = low$ess_bulk / (warmup_s + sampling_s),
    ms_per_gradient = 1000 * (warmup_s + sampling_s) / gradients
  ))
}
