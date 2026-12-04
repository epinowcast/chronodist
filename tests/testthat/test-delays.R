test_that("chronodist_delays() names the delays and builds a tree", {
  d <- chronodist_delays(c("onset", "onset", "hosp"), c("rep", "hosp", "death"))
  expect_s3_class(d, "chronodist_delays")
  expect_identical(d$name, c("", "onsethosp", "hospdeath"))
  st <- chronodist:::.delay_structure(d)
  expect_identical(st$events, c("onset", "hosp", "rep", "death"))
  expect_identical(st$order[1, 1], 1L)
  expect_identical(st$depth, 2L)
})

test_that("chronodist_delays() rejects structures that are not trees", {
  expect_error(
    chronodist_delays(c("a", "b"), c("c", "c")),
    "more than one parent"
  )
  expect_error(
    chronodist_delays(c("a", "b"), c("b", "a")),
    "exactly one root"
  )
  expect_error(
    chronodist_delays(c("a", "a"), c("b", "c"), name = c("x", "y1")),
    "lower case"
  )
})

test_that("pathways get their own structure", {
  d <- chronodist_delays(
    c("onset", "onset", "hosp"), c("report", "hosp", "death"),
    pathway = list(c("comm", "hosp"), "hosp", "hosp")
  )
  st <- chronodist:::.delay_structure(d)
  expect_identical(st$pathways, c("comm", "hosp"))
  expect_identical(st$active[1, ], c(1L, 0L, 1L, 0L))
  expect_identical(st$depth, c(1L, 2L))
})

test_that(".cd_dpar_spec() gives each delay suffixed parameters", {
  toy <- toy_structure()
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  d <- as_epidist_chronodist_model(ll, toy$delays, max_delay = 10)
  spec <- chronodist:::.cd_dpar_spec(d)
  expect_identical(
    spec$dpars,
    c("mu", "sigma", "muoh", "shapeoh", "muhd", "shapehd", "perror", "pmiss")
  )
  d2 <- as_epidist_chronodist_model(
    ll, toy$delays, max_delay = 10, real_time = FALSE, primary = "expgrowth"
  )
  spec2 <- chronodist:::.cd_dpar_spec(d2)
  expect_false("pmiss" %in% spec2$dpars)
  expect_true("pgrowth" %in% spec2$dpars)
})

test_that("delay families come from epidist", {
  skip_if_not_installed("flexsurv")
  d <- chronodist_delays(
    c("onset", "onset"), c("report", "hosp"),
    family = list(brms::exponential(), epidist::gengamma())
  )
  expect_identical(d$dist, c("exponential", "gengamma"))
  expect_identical(
    unlist(chronodist:::.delay_dpars(d)),
    c("mu", "muonsethosp", "sigmaonsethosp", "Qonsethosp")
  )
  pr <- chronodist:::.delay_priors(d)
  expect_true(all(c("", "muonsethosp", "sigmaonsethosp", "Qonsethosp") %in%
    pr$dpar))
  expect_error(chronodist_delays("a", "b", family = "nope"), "Unknown")
})

test_that("as_chronodist_delays() shares delays across chronofix groups", {
  delay_map <- data.frame(
    from = c("onset", "onset", "onset", "hosp"),
    to = c("report", "report", "hosp", "death"),
    group = c("community", "hospital", "hospital", "hospital"),
    distribution = c("gamma", "gamma", "log-normal", "gamma")
  )
  d <- as_chronodist_delays(delay_map)
  expect_identical(nrow(d), 3L)
  expect_identical(d$pathway[[1]], c("community", "hospital"))
  expect_identical(d$dist, c("gamma", "lognormal", "gamma"))
})

test_that("gengamma delays can be post-processed", {
  skip_if_not_installed("flexsurv")
  fam <- chronodist:::.cd_r_family("gengamma")
  mu <- 1.2
  sigma <- 0.6
  Q <- 0.8
  dens <- function(x) flexsurv::dgengamma(x, mu = mu, sigma = sigma, Q = Q)
  m1 <- stats::integrate(function(x) x * dens(x), 0, Inf)$value
  m2 <- stats::integrate(function(x) x^2 * dens(x), 0, Inf)$value
  expect_equal(fam$mean(mu, sigma, Q), m1, tolerance = 1e-6)
  expect_equal(fam$sd(mu, sigma, Q), sqrt(m2 - m1^2), tolerance = 1e-6)
  D <- 12L
  pmf <- chronodist:::.cd_pmf("gengamma", list(mu, sigma, Q), D)
  ref <- primarycensored::dpcens(
    0:(D - 1), flexsurv::pgengamma,
    pwindow = 1, swindow = 1, L = 0, D = D,
    mu = mu, sigma = sigma, Q = Q
  )
  expect_equal(as.numeric(pmf), ref, tolerance = 1e-6)
})
