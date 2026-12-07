# These read the source tree, so they only run from a checkout.
pkg_root <- testthat::test_path("..", "..")
has_source <- file.exists(file.path(pkg_root, "_pkgdown.yml"))

test_that("every method of an epidist generic has a reference page", {
  skip_if_not(has_source)
  ns <- readLines(file.path(pkg_root, "NAMESPACE"))
  methods <- regmatches(
    ns, regexpr("(?<=S3method\\()[^,]+,epidist_chronodist_model", ns,
      perl = TRUE
    )
  )
  methods <- sub(",", ".", methods, fixed = TRUE)
  expect_gt(length(methods), 0L)
  rd_files <- list.files(file.path(pkg_root, "man"), "\\.Rd$",
    full.names = TRUE
  )
  public <- unlist(lapply(rd_files, function(f) {
    rd <- tools::parse_Rd(f)
    tags <- vapply(rd, attr, character(1), "Rd_tag")
    keywords <- unlist(lapply(rd[tags == "\\keyword"], as.character))
    if ("internal" %in% keywords) {
      return(character(0))
    }
    return(unlist(lapply(rd[tags == "\\alias"], as.character)))
  }))
  expect_true(
    all(methods %in% public),
    info = toString(setdiff(methods, public))
  )
})

test_that("every reference group matches a documented family", {
  skip_if_not(has_source)
  skip_if_not_installed("yaml")
  ref <- yaml::read_yaml(file.path(pkg_root, "_pkgdown.yml"))$reference
  contents <- unlist(lapply(ref, `[[`, "contents"))
  concepts <- sub('^has_concept\\("(.+)"\\)$', "\\1", contents)
  rd_files <- list.files(file.path(pkg_root, "man"), "\\.Rd$",
    full.names = TRUE
  )
  documented <- unique(unlist(lapply(rd_files, function(f) {
    rd <- tools::parse_Rd(f)
    tags <- vapply(rd, attr, character(1), "Rd_tag")
    return(unlist(lapply(rd[tags == "\\concept"], as.character)))
  })))
  expect_true(
    all(concepts %in% documented),
    info = toString(setdiff(concepts, documented))
  )
})
