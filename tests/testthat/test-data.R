test_that("as_epidist_chronodist_model() stores relative dates", {
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA, NA)),
    report = as.Date(c("2025-01-04", "2025-01-06", NA)),
    hosp = as.Date(c(NA, "2025-01-05", NA)),
    age = c(10, 20, 30)
  )
  expect_message(
    as_epidist_chronodist_model(
      ll, delays,
      obs_time = as.Date("2025-01-10"), max_delay = 5
    ),
    "no recorded dates"
  )
  d <- suppressMessages(as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"), max_delay = 5
  ))
  expect_s3_class(d, "epidist_chronodist_model")
  expect_identical(nrow(d), 2L)
  expect_identical(d$cd_d1, c(0L, -100000L))
  expect_identical(d$cd_d2, c(3L, 1L))
  expect_identical(d$cd_d3, c(-100000L, 0L))
  expect_identical(d$cd_tobs, c(9L, 5L))
  expect_identical(d$age, c(10, 20))
  expect_identical(attr(d, "n_err_days"), 10L)
})

test_that("as_epidist_chronodist_model() caps distant observation times", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02")
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-06-01"), max_delay = 5
  )
  expect_identical(d$cd_tobs, 1L + 2L * 5L)
})

test_that("as_epidist_chronodist_model() checks its inputs", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-08")
  )
  expect_error(
    as_epidist_chronodist_model(ll, delays, obs_time = as.Date("2025-01-06")),
    "on or before"
  )
  grouped <- chronodist_delays(
    c("onset", "onset"), c("report", "death"),
    pathway = list(c("a", "b"), "b")
  )
  ll2 <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-08"),
    death = as.Date("2025-01-09"), grp = "a", stringsAsFactors = FALSE
  )
  expect_error(as_epidist_chronodist_model(ll2, grouped), "pathway")
  expect_error(
    as_epidist_chronodist_model(ll2, grouped, pathway = "grp"),
    "not in their pathway"
  )
})

test_that("transforming the data aggregates identical patterns", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-01")),
    report = as.Date(c("2025-01-03", "2025-01-04", "2025-01-02"))
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-03-01"), max_delay = 5
  )
  fam <- epidist::epidist_family(d, epidist::lognormal())
  form <- epidist::epidist_formula(d, fam, mu ~ 1)
  expect_message(
    epidist::epidist_transform_data_model(d, fam, form),
    "3 individuals to 2"
  )
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(d, fam, form)
  )
  expect_identical(sum(agg$n), 3)
  expect_s3_class(agg, "epidist_chronodist_model")
})

test_that("pmiss_by_event gives each event its own missingness dpar", {
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp_date"))
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp_date = as.Date(NA)
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"), pmiss_by_event = TRUE
  )
  spec <- .cd_dpar_spec(d)
  expect_true(all(
    c("pmissonset", "pmissreport", "pmisshospdate") %in% spec$dpars
  ))
  expect_false("pmiss" %in% spec$dpars)
  expect_identical(spec$lb[spec$dpars == "pmisshospdate"], 0)
  expect_identical(spec$links[spec$dpars == "pmisshospdate"], "logit")
  shared <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10")
  )
  expect_true("pmiss" %in% .cd_dpar_spec(shared)$dpars)
  expect_error(
    as_epidist_chronodist_model(
      ll, delays,
      real_time = FALSE, pmiss_by_event = TRUE
    ),
    "real_time"
  )
  prior <- epidist::epidist_model_prior(d, NULL)
  expect_true("pmisshospdate" %in% prior$dpar)
})

test_that("an entry event sets the root window and is checked", {
  delays <- chronodist_delays(c("onset", "hosp"), c("hosp", "death"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-03", NA)),
    hosp = as.Date(c("2025-01-05", "2025-01-06")),
    death = as.Date(NA)
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"),
    date_min = as.Date("2025-01-01"), entry = "hosp"
  )
  expect_identical(attr(d, "entry"), "hosp")
  expect_identical(d$cd_win, c(10L, 10L))
  plain <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10")
  )
  expect_null(attr(plain, "entry"))
  expect_identical(plain$cd_win, c(1L, 1L))
  expect_error(
    as_epidist_chronodist_model(ll, delays, entry = "admission"),
    "entry"
  )
  expect_error(
    as_epidist_chronodist_model(
      ll, delays,
      entry = "hosp", real_time = FALSE
    ),
    "real_time"
  )
  grouped <- chronodist_delays(
    c("onset", "onset"), c("report", "hosp"),
    pathway = list(c("a", "b"), "b")
  )
  ll2 <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-08"),
    hosp = as.Date(NA), grp = "b", stringsAsFactors = FALSE
  )
  expect_error(
    as_epidist_chronodist_model(ll2, grouped, pathway = "grp", entry = "hosp"),
    "every pathway"
  )
})

test_that("branches resolve outcome pathways from recorded dates", {
  delays <- chronodist_delays(
    c("onset", "onset", "hosp"), c("hosp", "report", "death"),
    pathway = list(
      c("alive", "dead", "comm"), c("alive", "dead", "comm"),
      "dead"
    )
  )
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-03", NA)),
    hosp = as.Date(c("2025-01-03", "2025-01-04", NA, "2025-01-05")),
    report = as.Date(NA),
    death = as.Date(c("2025-01-08", NA, NA, NA)),
    grp = c(NA, NA, "comm", "alive"), stringsAsFactors = FALSE
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    pathway = "grp", obs_time = as.Date("2025-01-10"),
    branches = c("dead", "alive")
  )
  st <- attr(d, "structure")
  # death recorded fixes the dead branch; otherwise unresolved; comm is not
  # a branch; a given branch is kept
  expect_identical(d$cd_branch, c(1L, 3L, 0L, 2L))
  expect_identical(
    st$pathways[d$cd_pathway], c("dead", "dead", "comm", "alive")
  )
  expect_identical(attr(d, "branches"), c("dead", "alive"))
  spec <- .cd_dpar_spec(d)
  expect_true("prob" %in% spec$dpars)
  expect_identical(spec$links[spec$dpars == "prob"], "logit")
  expect_identical(spec$ub[spec$dpars == "prob"], 1)
  prior <- epidist::epidist_model_prior(d, NULL)
  expect_true("prob" %in% prior$dpar)
  plain <- as_epidist_chronodist_model(
    ll[3, ], delays,
    pathway = "grp", obs_time = as.Date("2025-01-10")
  )
  expect_identical(plain$cd_branch, 0L)
  expect_false("prob" %in% .cd_dpar_spec(plain)$dpars)
  expect_error(
    as_epidist_chronodist_model(
      ll, delays,
      pathway = "grp", branches = c("dead", "gone")
    ),
    "branches"
  )
  expect_error(
    as_epidist_chronodist_model(ll, delays, pathway = "grp"),
    "not in"
  )
})
