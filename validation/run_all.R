# Runs the whole validation and compares the new files of results/ with the published ones. From the root of the repository:
#   Rscript validation/run_all.R          everything, from the download of the data
#   Rscript validation/run_all.R 04       from the script 04 on, for instance after an interruption
# The published files are kept in work/published/ the first time. The output of each script goes to work/log/.
SCRIPTS <- c("01_data", "02_elo", "03_grid", "03a_start", "03b_goals", "03c_home_advantage", "04_forecasts", "04b_available_odds", "05_dynamic", "06_tables")
needed <- c("tidyverse", "ggtext", "rmarkdown"); missing <- needed[!vapply(needed, requireNamespace, TRUE, quietly = TRUE)]
if (length(missing)) stop("Install these packages first: ", paste(missing, collapse = ", "))
if (!file.exists("validation/common.R")) stop("Run it from the root of the repository")

from <- commandArgs(TRUE); first <- if (length(from)) which(startsWith(SCRIPTS, from[1]))[1] else 1
if (is.na(first)) stop("There is no script ", from[1], ". Scripts: ", paste(SCRIPTS, collapse = ", "))
OLD <- "work/published"; LOG <- "work/log"; dir.create(LOG, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(OLD)) { dir.create(OLD); invisible(file.copy(list.files("results", "[.]csv$", full.names = TRUE), OLD)) }

for (s in SCRIPTS[first:length(SCRIPTS)]) {
  cat(sprintf("%-22s", s)); t0 <- Sys.time(); log <- file.path(LOG, paste0(s, ".txt"))
  status <- system2(file.path(R.home("bin"), "Rscript"), file.path("validation", paste0(s, ".R")), stdout = log, stderr = log)
  cat(sprintf("%5.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (status != 0) { cat(tail(readLines(log, warn = FALSE), 10), sep = "\n"); stop(s, " failed (see ", log, "). To continue: Rscript validation/run_all.R ", sub("_.*", "", s), call. = FALSE) }
}

# Largest difference between two tables; NA if they do not have the same rows and columns or some text is different
difference <- function(a, b) {
  if (!identical(dim(a), dim(b)) || !identical(names(a), names(b))) return(NA_real_)
  d <- mapply(function(x, y) if (!identical(is.na(x), is.na(y))) NA_real_ else if (is.numeric(x) && is.numeric(y)) max(0, abs(x - y), na.rm = TRUE) else if (identical(as.character(x), as.character(y))) 0 else NA_real_, a, b)
  max(d)
}
cat("\nNew results against the published ones\n"); same <- TRUE
for (f in setdiff(list.files(OLD), "versions.csv")) {
  d <- if (file.exists(file.path("results", f))) difference(read.csv(file.path(OLD, f)), read.csv(file.path("results", f))) else NA; same <- same && !is.na(d) && d < 1e-6
  cat(sprintf("  %-28s %s\n", f, if (is.na(d)) "DIFFERENT" else if (d < 1e-6) "same" else sprintf("largest difference %.2g", d)))
}
cat(if (same) "All the files are the same.\n" else "Small differences can come from other versions of R, of the packages (results/versions.csv) or of the data of the source.\n")
