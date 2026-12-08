# Draws of the perror intercepts, four chains of ten draws.
perror_draws <- function(shared, offsets = list(), n = 10) {
  cols <- c(
    list(b_perror_Intercept = shared),
    stats::setNames(offsets, paste0("b_perror", names(offsets), "_Intercept"))
  )
  chains <- length(shared)
  draws <- lapply(cols, function(x) rep(x, each = n))
  draws$.chain <- rep(seq_len(chains), each = n)
  draws$.iteration <- rep(seq_len(n), times = chains)
  draws$.draw <- seq_len(n * chains)
  return(posterior::as_draws_df(as.data.frame(draws)))
}

check_with <- function(draws, ...) {
  testthat::local_mocked_bindings(.cd_perror_draws = function(object) draws)
  return(chronodist_check_fit(list(), ...))
}

test_that("a chain with perror near 1 beside others that are not warns", {
  draws <- perror_draws(c(-3, -3, 4, -3))
  expect_warning(
    check_with(draws),
    "chain 3"
  )
  expect_warning(check_with(draws), "refit", ignore.case = TRUE)
})

test_that("chains that agree do not warn", {
  expect_no_warning(check_with(perror_draws(c(-3, -3.2, -2.8, -3))))
})

test_that("a per-event offset near 1 warns and names the event", {
  draws <- perror_draws(
    c(-3, -3), offsets = list(report = c(0, 7))
  )
  expect_warning(check_with(draws), "report")
})

test_that("the threshold is a number on the probability scale", {
  draws <- perror_draws(c(-3, -3, 1))
  expect_no_warning(check_with(draws))
  expect_warning(check_with(draws, threshold = 0.5), "chain 3")
})

test_that("the check returns the chain means invisibly", {
  out <- withr::with_options(
    list(warn = -1), check_with(perror_draws(c(-3, 4)))
  )
  expect_s3_class(out, "tbl_df")
  expect_named(out, c("parameter", ".chain", "perror", "flagged"))
  expect_equal(out$flagged, c(FALSE, TRUE))
})

test_that("a fit without perror draws passes silently", {
  draws <- posterior::as_draws_df(data.frame(
    b_mu_Intercept = 1:4, .chain = 1L, .iteration = 1:4, .draw = 1:4
  ))
  expect_no_warning(check_with(draws[0, ]))
})
