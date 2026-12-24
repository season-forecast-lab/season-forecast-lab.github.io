# Forecast of the current season from football-data.co.uk only: results and average odds of the played matches and, when they are
# published, odds of the next round. It writes the same files as the live system (data/live/), which make_page.R draws.
# The live system uses the same code, with the results of the last hours and the odds of more bookmakers, so its figures
# differ slightly from the ones obtained here.
# Usage: Rscript run_forecast.R [season]          season: "2627" by default; about one minute
suppressPackageStartupMessages({ library(dplyr); library(readr) })
source("R/model.R", encoding = "UTF-8"); source("R/data.R", encoding = "UTF-8")
season <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "2627"
set.seed(2627)

status <- NULL
for (d in names(DIVISIONS)) {
  file <- tempfile(fileext = ".csv")
  download.file(sprintf(FD_URL, season, FD_DIVISION[[d]]), file, mode = "wb", quiet = TRUE)
  played <- read_football_data(file)
  J <- nrow(played) / (DIVISIONS[[d]]$n_teams / 2)
  elo <- if (J < ELO_J_MAX) clubelo_ratings(sort(unique(c(played$home, played$away))))
  upcoming <- read_fixtures(d)
  f <- forecast_division(played, d, upcoming, elo)
  write_csv(mutate(f$forecast, expected = round(expected, 3)), sprintf("data/live/forecast_%s.csv", d))
  write_csv(select(played, date, home, away, hg, ag), sprintf("data/live/matches_%s.csv", d))
  status <- bind_rows(status, tibble(
    division = d, updated_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), matches_played = nrow(played), J = round(J, 2),
    elo_weight = elo_weight(J, DIVISIONS[[d]]$elo_weight, !is.null(elo)), upcoming_with_odds = NROW(upcoming), n_sim = N_SIM, model_version = MODEL_VERSION))
  cat("\n", DIVISIONS[[d]]$name, ": ", nrow(played), " matches played, ", NROW(upcoming), " upcoming matches with odds\n", sep = "")
  print(as.data.frame(mutate(f$forecast, across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
}
write_csv(status, "data/live/status.csv")
