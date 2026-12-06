# Extracted from test-delays.R:56

# test -------------------------------------------------------------------------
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
      "pmiss", "perroronset", "perrorhosp", "perrorreport", "perrordeath",
      "pmissonset", "pmisshosp", "pmissreport", "pmissdeath"
    )
  )
