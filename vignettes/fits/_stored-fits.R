# chronofix fits do not depend on epidisttree, so they are fitted by the
# fit-chronofix workflow and stored as assets of the `chronofix-fits`
# release. Each article that compares with chronofix declares its fits in
# the chunks it marks `chronofix = TRUE` (see `_plan.R`). Knits download the
# summaries into `dir` and read them, so a knit never fits chronofix.

# The key of a fit: an md5 of its arguments, the code of `fn`, `extra` and
# the chronofix version. `extra` must hold every global that `fn` uses, or a
# change to one is missed.
chronofix_key <- function(fn, args, extra = NULL) {
  cf_version <- unlist(
    utils::packageDescription("chronofix")[c("Version", "RemoteSha")]
  )
  # A serialised object starts with a 14 byte header that records the R
  # version. It is dropped, so a new R release does not force a refit.
  # The code of `fn` is deparsed without its source references, so the key
  # does not depend on how the code was parsed or on its comments.
  code <- deparse(
    fn,
    control = c("keepNA", "keepInteger", "niceNames", "showAttributes")
  )
  key <- serialize(
    list(args, code, extra, cf_version), NULL,
    version = 2
  )[-(1:14)]
  return(unname(tools::md5sum(bytes = key)))
}

# The release asset that holds the summary of `key` for the fits in `dir`.
chronofix_asset <- function(dir, key) {
  return(paste0(basename(dir), "--", key, ".rds"))
}

# Wraps `fn` so that a call reads the stored summary for its arguments. If
# there is none, the call fails when `CHRONOFIX_NO_FIT` is set, as in CI
# knits, and otherwise fits and stores it, as in a local knit.
stored_fits <- function(fn, dir, extra = NULL) {
  force(fn)
  force(extra)
  return(function(...) {
    key <- chronofix_key(fn, list(...), extra)
    path <- file.path(dir, paste0(key, ".rds"))
    if (file.exists(path)) {
      return(readRDS(path))
    }
    if (nzchar(Sys.getenv("CHRONOFIX_NO_FIT"))) {
      stop(
        "The chronofix summary ", chronofix_asset(dir, key), " is not ",
        "on the chronofix-fits release. Declare the fit in the ",
        "`chronofix_fits` of the article and run the fit-chronofix workflow.",
        call. = FALSE
      )
    }
    out <- fn(...)
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    saveRDS(out, path)
    return(out)
  })
}
