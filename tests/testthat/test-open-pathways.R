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
