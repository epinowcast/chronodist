skip_on_cran()
skip_if_no_cmdstan()

skip_if_not_installed("callr")

# The log density and gradient at `a` of a model that sums terms which are
# all -Inf with one that is finite. The model methods are loaded in a new R
# session, as in test-int-threading.R.
impossible_density <- function(body, a) {
  data <- suppressMessages(as_epidist_chronodist_model(
    data.frame(
      onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
      hosp = as.Date(NA), death = as.Date(NA)
    ),
    toy_structure()$delays,
    obs_date = as.Date("2025-01-02"), max_delay = 6L, primary = "uniform"
  ))
  code <- paste(
    cd_functions_code(data),
    "parameters { real<lower=0, upper=1> a; }",
    "model {", body, "}",
    sep = "\n"
  )
  return(callr::r(
    function(code, a, path) {
      cmdstanr::set_cmdstan_path(path)
      mod <- cmdstanr::cmdstan_model(
        cmdstanr::write_stan_file(code),
        compile_model_methods = TRUE, force_recompile = TRUE, quiet = TRUE
      )
      suppressWarnings(mod$sample(
        data = list(), chains = 1, iter_warmup = 5, iter_sampling = 1,
        refresh = 0, show_messages = FALSE, init = 0.5
      )) -> fit
      u <- fit$unconstrain_draws(format = "draws_matrix")[1, ] * 0 + a
      return(list(
        lp = fit$log_prob(as.numeric(u)),
        grad = fit$grad_log_prob(as.numeric(u))
      ))
    },
    args = list(code = code, a = a, path = cmdstanr::cmdstan_path())
  ))
}

test_that("terms that are all impossible keep the gradient finite", {
  # A bare log_sum_exp() of -Inf terms has a NaN gradient.
  body <- "
    vector[2] x = rep_vector(negative_infinity(), 2);
    x[1] += 0 * a;
    target += log_sum_exp(chronodist_log_sum_exp(x), log(a));
    target += log_sum_exp(chronodist_log(0 * a), log(a));
  "
  out <- impossible_density(body, qlogis(0.3))
  expect_true(is.finite(out$lp))
  expect_true(all(is.finite(out$grad)))
})
