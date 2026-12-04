# Prepare the West African Ebola line list used by chronofix-analysis.
#
# The data are the supplementary line list of Garske et al. (2017),
# "Heterogeneities in the case fatality ratio in the West African Ebola
# outbreak 2013-2016", Phil. Trans. R. Soc. B 372: 20160308
# (doi:10.1098/rstb.2016.0308), built from cases reported to the WHO by the
# ministries of health of Guinea, Liberia and Sierra Leone (WHO Ebola
# Response Team). The file is not shipped with chronodist. It is downloaded
# from the chronofix-analysis repository (epic-ic/chronofix-analysis) at a
# pinned commit, and filtered exactly as chronofix-analysis does
# (src/ebola_fit/support.R).
#
# Run from the package root: Rscript data-raw/ebola-data.R
# Writes data-raw/cache/ebola-linelist.rds (git ignored).

cfa_commit <- "3c1317d859772a83b46045efc48c47d153bdb808"
cfa_url <- file.path(
  "https://raw.githubusercontent.com/epic-ic/chronofix-analysis",
  cfa_commit, "src", "ebola_fit", "rstb20160308supp1.csv"
)

cache <- file.path("data-raw", "cache")
dir.create(cache, showWarnings = FALSE, recursive = TRUE)
raw_file <- file.path(cache, "rstb20160308supp1.csv")
if (!file.exists(raw_file)) {
  utils::download.file(cfa_url, raw_file, mode = "wb")
}
raw <- utils::read.csv(raw_file)

# The chronofix-analysis filter: confirmed, non-retrospective cases with a
# known final status and hospitalisation, and at least one date.
raw$row_id <- seq_len(nrow(raw))
keep <- raw$EpiCaseDef == "confirmed" &
  !is.na(raw$FinalStatus) &
  !raw$retrospective &
  !is.na(raw$HospitalizedEver)
d <- raw[keep, ]
hosp <- ifelse(d$HospitalizedEver == "Yes", "hospitalised", "community")
outcome <- ifelse(d$FinalStatus == "Dead", "dead", "alive")
ebola <- data.frame(
  stringsAsFactors = FALSE,
  row_id = d$row_id,
  country = d$Country,
  pathway = paste(hosp, outcome, sep = "-"),
  outcome = outcome,
  onset = as.Date(d$DateOnset),
  onset_inferred = as.Date(d$DateOnsetInferred),
  case_report = as.Date(d$DateReport),
  hospitalisation = as.Date(d$DateHospitalCurrentAdmit),
  outcome_report = as.Date(d$DateOutcomeComp)
)
ebola$outcome_report[ebola$pathway == "community-alive"] <- NA
events <- c("onset", "case_report", "hospitalisation", "outcome_report")
ebola <- ebola[rowSums(!is.na(ebola[events])) > 0, ]
rownames(ebola) <- NULL

saveRDS(ebola, file.path(cache, "ebola-linelist.rds"))
message("Saved ", nrow(ebola), " cases.")
print(table(ebola$pathway))
