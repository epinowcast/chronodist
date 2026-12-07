# Lists and runs the chronofix fits that articles declare in
# `vignettes/fits/<article>.R`. Each declaration, sourced from the folder of
# its article, defines `chronofix_fits`: a list of `fn`, `dir`, `extra` and
# `args`, a list of the argument lists of every fit the article uses.
# Run from the package root.
source(file.path("vignettes", "fits", "_stored-fits.R"))

# Sources the declaration of `article` and returns its `chronofix_fits`.
chronofix_declaration <- function(article) {
  src <- c(
    file.path("vignettes", "articles", paste0(article, ".Rmd.orig")),
    file.path("vignettes", paste0(article, ".Rmd.orig"))
  )
  src <- src[file.exists(src)]
  if (length(src) == 0) {
    stop("No .Rmd.orig file for the declaration ", article, call. = FALSE)
  }
  decl <- normalizePath(file.path("vignettes", "fits", paste0(article, ".R")))
  owd <- setwd(dirname(src[1]))
  on.exit(setwd(owd), add = TRUE)
  env <- new.env(parent = globalenv())
  sys.source(decl, envir = env)
  return(env$chronofix_fits)
}

# Every declared fit, with its article, index and key.
chronofix_jobs <- function() {
  decls <- list.files(
    file.path("vignettes", "fits"),
    pattern = "^[^_].*[.]R$"
  )
  if (length(decls) == 0) {
    return(data.frame(
      article = character(), index = integer(), key = character(),
      asset = character(), stringsAsFactors = FALSE
    ))
  }
  out <- lapply(sub("[.]R$", "", decls), \(article) {
    fits <- chronofix_declaration(article)
    keys <- vapply(
      fits$args, \(x) chronofix_key(fits$fn, x, fits$extra),
      character(1)
    )
    return(data.frame(
      article = article, index = seq_along(keys), key = keys,
      asset = paste0(basename(fits$dir), "--", keys, ".rds"),
      stringsAsFactors = FALSE
    ))
  })
  return(do.call(rbind, out))
}

# Fits job `index` of `article`, checks its key and saves the summary as
# the release asset name in `out_dir`.
chronofix_fit <- function(article, index, key, out_dir) {
  fits <- chronofix_declaration(article)
  fit_args <- fits$args[[index]]
  if (chronofix_key(fits$fn, fit_args, fits$extra) != key) {
    stop("The key of ", article, " fit ", index, " changed", call. = FALSE)
  }
  out <- do.call(fits$fn, fit_args)
  path <- file.path(out_dir, paste0(basename(fits$dir), "--", key, ".rds"))
  saveRDS(out, path)
  return(path)
}
