open_delays <- function() {
  return(chronodist_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
    pathway = list(c("alive", "dead"), "dead", "alive"),
    name = c("hosp", "death", "discharge")
  ))
}

open_linelist <- function() {
  return(data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03", NA)),
    hosp = as.Date(c("2025-01-04", "2025-01-05", "2025-01-06", "2025-01-07")),
    death = as.Date(c("2025-01-10", NA, NA, NA)),
    discharge = as.Date(c(NA, "2025-01-20", NA, NA))
  ))
}

# Possible pathways of each row, from the bitmask in `cd_paths`.
possible <- function(data) {
  pathways <- attr(data, "structure")$pathways
  return(lapply(data$cd_paths, function(m) {
    return(pathways[bitwAnd(m, 2^(seq_along(pathways) - 1)) > 0])
  }))
}

test_that("a list-column pathway gives each row its possible pathways", {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  data <- as_epidist_chronodist_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  )
  expect_identical(
    possible(data),
    list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  )
  # The model row takes the first possible pathway
  expect_identical(
    attr(data, "structure")$pathways[data$cd_pathway],
    c("dead", "alive", "alive", "alive")
  )
  expect_identical(data$pathway, c("dead", "alive", "alive", "alive"))
})

test_that("NA in a character pathway means any pathway", {
  ll <- open_linelist()
  ll$pathway <- c("dead", "alive", NA, NA)
  data <- as_epidist_chronodist_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  )
  expect_identical(
    possible(data),
    list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  )
})

test_that("recorded events narrow the possible pathways", {
  ll <- open_linelist()
  ll$pathway <- NA_character_
  data <- as_epidist_chronodist_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  )
  # A death date rules out alive, and a discharge date rules out dead
  expect_identical(
    possible(data),
    list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  )
})

test_that("a row with no possible pathway errors", {
  ll <- open_linelist()
  ll$pathway <- list("alive", "alive", "alive", "alive")
  expect_error(
    as_epidist_chronodist_model(
      ll, open_delays(),
      pathway = "pathway", obs_date = as.Date("2025-01-25")
    ),
    "not in any of their possible pathways"
  )
})

test_that("an unknown pathway in a list-column errors", {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "lost"), "dead")
  expect_error(
    as_epidist_chronodist_model(
      ll, open_delays(),
      pathway = "pathway", obs_date = as.Date("2025-01-25")
    ),
    "lost"
  )
})

test_that("rows with one pathway are fitted as before", {
  ll <- open_linelist()
  ll$pathway <- c("dead", "alive", "alive", "dead")
  data <- as_epidist_chronodist_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  )
  expect_identical(lengths(possible(data)), rep(1L, 4))
  expect_false(attr(data, "cd_open"))
})

# Two pathways sharing onset to hosp, then death or discharge
toy_open <- function() {
  delays <- with_families(
    chronodist_delays(
      from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
      pathway = list(c("alive", "dead"), "dead", "alive"),
      name = c("oh", "hd", "hc")
    ),
    chronodist_family("lognormal", hd = "gamma", hc = "weibull")
  )
  return(list(delays = delays, st = .cd_delay_structure(delays)))
}

# Parameters for one pathway, so pathways can differ as with a pathway
# covariate
toy_open_pars <- function(D, shift = 0) {
  return(list(
    pmf = list(
      .cd_pmf("lognormal", list(0.8 + shift, 0.5), D, D),
      .cd_pmf("gamma", list(2 + shift, 2), D, D),
      .cd_pmf("weibull", list(2.5, 1.5 + shift), D, D)
    ),
    perror = 0.1, pmiss = 0.2 + shift / 10
  ))
}

test_that("the R mixture likelihood matches brute-force enumeration", {
  toy <- toy_open()
  D <- 5L
  # alive is pathway 1 and dead pathway 2
  pars <- list(toy_open_pars(D), toy_open_pars(D, shift = 0.3))
  lpp <- log(c(0.7, 0.3))
  cases <- list(
    open = list(dates = c(0L, 2L, NA, NA), set = 1:2),
    dead = list(dates = c(0L, 2L, 4L, NA), set = 2L),
    alive = list(dates = c(NA, 0L, NA, 3L), set = 1L),
    hosp_only = list(dates = c(NA, 0L, NA, NA), set = 1:2)
  )
  ev <- match(toy$st$events, c("onset", "hosp", "death", "discharge"))
  for (case in names(cases)) {
    x <- cases[[case]]
    dates <- x$dates[ev]
    tobs <- 8L
    win <- 6L
    tref <- -3L
    mix <- .cd_mix_loglik(
      dates, x$set, lpp, tobs, tref, win, pars, toy$st, D
    )
    lnum <- vapply(x$set, function(k) {
      return(lpp[k] + brute_loglik(
        dates, k, tobs, tref, win, pars[[k]], toy$st, D
      ) + brute_cond_lnorm(k, 0L, pars[[k]], toy$st, D, win, tobs = tobs))
    }, numeric(1))
    lden <- vapply(1:2, function(k) {
      return(lpp[k] + brute_cond_lnorm(
        k, 0L, pars[[k]], toy$st, D, win, tobs = tobs
      ))
    }, numeric(1))
    lse <- function(x) max(x) + log(sum(exp(x - max(x))))
    expect_equal(
      mix, lse(lnum) - lse(lden),
      tolerance = 1e-10, label = case
    )
  }
})

open_model <- function(pathway) {
  ll <- open_linelist()
  ll$pathway <- pathway
  return(as_epidist_chronodist_model(
    ll, with_families(open_delays()),
    pathway = "pathway", obs_date = as.Date("2025-01-25")
  ))
}

test_that("each pathway but the first has a ppath parameter", {
  data <- open_model(c("dead", "alive", NA, NA))
  spec <- .cd_dpar_spec(data)
  # alive is the reference, as pathways are sorted
  expect_identical(spec$ppath, "ppathdead")
  expect_true("ppathdead" %in% spec$dpars)
  expect_identical(spec$links[spec$dpars == "ppathdead"], "identity")
})

test_that("ppath is free when a row is open and fixed otherwise", {
  open <- .cd_fixed_dpars(open_model(c("dead", "alive", NA, NA)))
  expect_false("ppathdead" %in% names(open))
  known <- .cd_fixed_dpars(open_model(c("dead", "alive", "alive", "dead")))
  expect_identical(known$ppathdead$value, 0)
  # A formula for any ppath parameter frees them all
  expect_identical(known$ppathdead$freed_by, "ppathdead")
})

test_that("ppath has a logistic(0, 1) prior", {
  data <- open_model(c("dead", "alive", NA, NA))
  prior <- epidist_model_prior.epidist_chronodist_model(
    data, brms::bf(mu ~ 1)
  )
  expect_identical(
    prior$prior[prior$dpar == "ppathdead" & prior$class == "Intercept"],
    "logistic(0, 1)"
  )
})

test_that("a single pathway has no ppath parameter", {
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp = as.Date("2025-01-04")
  )
  data <- as_epidist_chronodist_model(ll, with_families(delays))
  expect_length(.cd_dpar_spec(data)$ppath, 0)
})
