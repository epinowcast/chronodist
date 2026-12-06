test_that("chronodist_delays() names the delays and builds a tree", {
  d <- chronodist_delays(c("onset", "onset", "hosp"), c("rep", "hosp", "death"))
  expect_s3_class(d, "chronodist_delays")
  expect_identical(d$name, c("", "onsethosp", "hospdeath"))
  st <- .delay_structure(d)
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
  st <- .delay_structure(d)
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
  d <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-10"), max_delay = 10, primary = "uniform"
  )
  spec <- .cd_dpar_spec(d)
  expect_identical(
    spec$dpars,
    c(
      "mu", "sigma", "muoh", "shapeoh", "muhd", "shapehd", "perror",
      "pmissonset", "pmisshosp", "pmissreport", "pmissdeath"
    )
  )
  d2 <- as_epidist_chronodist_model(
    ll, toy$delays,
    max_delay = 10, primary = "expgrowth"
  )
  spec2 <- .cd_dpar_spec(d2)
  expect_true("pmissonset" %in% spec2$dpars)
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
    unlist(.delay_dpars(d)),
    c("mu", "muonsethosp", "sigmaonsethosp", "Qonsethosp")
  )
  pr <- .delay_priors(d)
  expect_true(all(c("", "muonsethosp", "sigmaonsethosp", "Qonsethosp") %in%
    pr$dpar))
  expect_error(
    chronodist_delays("a", "b", family = "nope"), "not a supported family"
  )
})

test_that("family names are resolved by epidist", {
  skip_if_not_installed("flexsurv")
  d <- chronodist_delays(
    c("onset", "onset", "onset"), c("report", "hosp", "death"),
    family = c("gamma", "gengamma", "exponential")
  )
  expect_identical(d$dist, c("gamma", "gengamma", "exponential"))
  expect_identical(d$family[[1]]$link, "log")
  expect_identical(
    d$family[[2]]$param, epidist::epidist_family(NULL, "gengamma")$param
  )
})

test_that("stats families and family functions keep every link", {
  links <- function(d) {
    return(lapply(d$family, function(f) c(f$link, f$other_links)))
  }
  ref <- chronodist_delays(
    c("onset", "onset"), c("report", "hosp"),
    family = list(brms::brmsfamily("gamma", link = "log"), brms::lognormal())
  )
  d <- chronodist_delays(
    c("onset", "onset"), c("report", "hosp"),
    family = list(Gamma(link = "log"), brms::lognormal)
  )
  expect_identical(d$dist, c("gamma", "lognormal"))
  expect_identical(links(d), links(ref))
  expect_identical(links(d), list(c("log", "log"), c("identity", "log")))
})

test_that("as_chronodist_delays() shares delays across chronofix groups", {
  delay_map <- data.frame(
    from = c("onset", "onset", "onset", "hosp"),
    to = c("report", "report", "hosp", "death"),
    group = c("community", "hospital", "hospital", "hospital"),
    distribution = c("gamma", "gamma", "log-normal", "gamma"),
    stringsAsFactors = FALSE
  )
  d <- as_chronodist_delays(delay_map)
  expect_identical(nrow(d), 3L)
  expect_identical(d$pathway[[1]], c("community", "hospital"))
  expect_identical(d$dist, c("gamma", "lognormal", "gamma"))
})

test_that("gengamma delays give the primarycensored pmf", {
  skip_if_not_installed("flexsurv")
  mu <- 1.2
  sigma <- 0.6
  Q <- 0.8
  D <- 12L
  pmf <- .cd_pmf("gengamma", list(mu, sigma, Q), D)
  ref <- primarycensored::dpcens(
    0:(D - 1), flexsurv::pgengamma,
    pwindow = 1, swindow = 1, L = 0, D = D,
    mu = mu, sigma = sigma, Q = Q
  )
  expect_equal(as.numeric(pmf), ref, tolerance = 1e-6)
})

test_that("delay families take their R functions from primarycensored", {
  expect_identical(.cd_dist_fn("lognormal"), stats::plnorm)
  expect_identical(.cd_dist_fn("gamma", "d"), stats::dgamma)
  expect_identical(.cd_dist_fn("weibull", "r"), stats::rweibull)
  expect_identical(.cd_dist_fn("exponential", "q"), stats::qexp)
  skip_if_not_installed("flexsurv")
  expect_identical(.cd_dist_fn("gengamma"), flexsurv::pgengamma)
})

test_that("brms parameters map to native ones and back from moments", {
  expect_identical(
    .cd_native("lognormal", list(1.5, 0.4)),
    list(meanlog = 1.5, sdlog = 0.4)
  )
  expect_identical(
    .cd_native("gamma", list(4, 2)),
    list(shape = 2, rate = 0.5)
  )
  expect_identical(.cd_native("exponential", list(4)), list(rate = 0.25))
  expect_error(.cd_native("beta", list(1, 1)), "not yet available")
  # The inverse gives back the mean and sd
  moments <- list(
    lognormal = function(a) {
      m <- exp(a$meanlog + a$sdlog^2 / 2)
      return(c(m, m * sqrt(exp(a$sdlog^2) - 1)))
    },
    gamma = function(a) {
      return(c(a$shape / a$rate, sqrt(a$shape) / a$rate))
    },
    weibull = function(a) {
      g1 <- gamma(1 + 1 / a$shape)
      return(a$scale * c(g1, sqrt(gamma(1 + 2 / a$shape) - g1^2)))
    }
  )
  for (family in names(moments)) {
    args <- .cd_native(family, .cd_from_moments(family, 6, 3))
    expect_equal(moments[[family]](args), c(6, 3), tolerance = 1e-4)
  }
  expect_identical(.cd_from_moments("exponential", 6, 6), list(mu = 6))
  expect_null(.cd_from_moments("gengamma", 6, 3))
})
