# Draws the forecast page (site/index.html) from data/live/.
# Usage: Rscript make_page.R          needs pandoc (included in RStudio)
suppressPackageStartupMessages(library(dplyr))
source("R/model.R", encoding = "UTF-8"); source("R/matchdays.R", encoding = "UTF-8"); source("R/charts.R", encoding = "UTF-8")

# "23 December 2026, 23:09" in Spanish time, whatever the language of the system
english_time <- function(t) {
  t <- as.POSIXct(t, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  p <- as.POSIXlt(t, tz = "Europe/Madrid")
  sprintf("%d %s %d, %02d:%02d", p$mday, month.name[p$mon + 1], p$year + 1900L, p$hour, p$min)
}

dir.create("site", showWarnings = FALSE)
rmarkdown::render("page.Rmd", output_file = "index.html", output_dir = "site", intermediates_dir = tempfile("page"), quiet = TRUE,
                  envir = new.env(parent = globalenv()))
message("Written: site/index.html")
