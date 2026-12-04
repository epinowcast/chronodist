# Combine the per-fit results of data-raw/benchmark.R into one file.
#
# Usage: Rscript data-raw/benchmark-combine.R [input dir] [output file]
# The input directory (default data-raw/cache/benchmark) is searched
# recursively for benchmark-*.csv, so it can hold one folder per workflow
# artifact. The output defaults to inst/extdata/benchmark-results.csv.

args <- commandArgs(trailingOnly = TRUE)
in_dir <- if (length(args) > 0) {
  args[1]
} else {
  file.path("data-raw", "cache", "benchmark")
}
out_file <- if (length(args) > 1) {
  args[2]
} else {
  file.path("inst", "extdata", "benchmark-results.csv")
}

files <- list.files(
  in_dir,
  pattern = "^benchmark-.*\\.csv$", recursive = TRUE, full.names = TRUE
)
if (length(files) == 0) {
  stop("No benchmark results found in ", in_dir, ".", call. = FALSE)
}
results <- lapply(files, utils::read.csv, stringsAsFactors = FALSE)
cols <- unique(unlist(lapply(results, names)))
results <- lapply(results, function(d) {
  d[setdiff(cols, names(d))] <- NA
  return(d[cols])
})
results <- do.call(rbind, results)
results <- results[order(results$n, results$package, results$quantity), ]

# Fits of one size must have used the same simulated data.
check <- unique(results[c("n", "data_rows", "data_sum")])
if (anyDuplicated(check$n)) {
  stop("Fits of the same size used different data.", call. = FALSE)
}

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
utils::write.csv(results, out_file, row.names = FALSE)
message("Wrote ", nrow(results), " rows from ", length(files), " fits.")
summary_cols <- c("package", "n", "unique_rows", "wall_s", "s_per_1000_ess")
print(unique(results[summary_cols]), row.names = FALSE)
