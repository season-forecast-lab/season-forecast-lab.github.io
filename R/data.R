# Data sources. No third-party data are redistributed in this repository: the functions below read them from the source.

FD_URL <- "https://www.football-data.co.uk/mmz4281/%s/%s.csv"          # season ("2627") and division
FD_DIVISION <- c(first = "SP1", second = "SP2")

# Results and average pre-match odds of a football-data.co.uk file, in date order. The average is the Betbrain average (BbAv) up
# to 2018/19 and the market average (Avg) from 2019/20
read_football_data <- function(file) {
  d <- suppressWarnings(suppressMessages(readr::read_csv(file, show_col_types = FALSE)))
  avg <- if ("AvgH" %in% names(d)) "Avg" else "BbAv"
  d |>
    dplyr::filter(!is.na(HomeTeam), !is.na(FTHG)) |>
    dplyr::transmute(date = lubridate::dmy(Date), home = HomeTeam, away = AwayTeam, hg = FTHG, ag = FTAG, res = result_of(FTHG, FTAG),
                     odds_1 = .data[[paste0(avg, "H")]], odds_x = .data[[paste0(avg, "D")]], odds_2 = .data[[paste0(avg, "A")]],
                     odds_over = .data[[paste0(avg, ">2.5")]], odds_under = .data[[paste0(avg, "<2.5")]]) |>
    dplyr::arrange(date)
}

# Upcoming matches with odds (football-data.co.uk publishes them a few days before each round); NULL if there are none
read_fixtures <- function(division, file = "https://www.football-data.co.uk/fixtures.csv") {
  d <- tryCatch(suppressWarnings(suppressMessages(readr::read_csv(file, show_col_types = FALSE))), error = function(e) NULL)
  if (is.null(d) || !all(c("Div", "AvgH", "AvgD", "AvgA") %in% names(d))) return(NULL)
  d <- d |>
    dplyr::filter(Div == FD_DIVISION[[division]], !is.na(AvgH)) |>
    dplyr::transmute(date = lubridate::dmy(Date), home = HomeTeam, away = AwayTeam, odds_1 = AvgH, odds_x = AvgD, odds_2 = AvgA)
  if (nrow(d)) d
}

# Season before a given one: "2627" -> "2526"
season_before <- function(season) { y <- as.integer(substr(season, 1, 2)); sprintf("%02d%02d", (y - 1) %% 100, y) }

# Matches of the previous season with their odds, needed only before the third matchday. The file is downloaded once and kept in
# data/football-data/ (not in the repository)
read_previous_season <- function(division, season, folder = "data/football-data") {
  file <- file.path(folder, sprintf("%s_%s.csv", FD_DIVISION[[division]], season_before(season)))
  if (!file.exists(file)) {
    dir.create(folder, showWarnings = FALSE, recursive = TRUE)
    download.file(sprintf(FD_URL, season_before(season), FD_DIVISION[[division]]), file, mode = "wb", quiet = TRUE)
  }
  read_football_data(file)
}
