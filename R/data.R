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

# ClubElo ratings on a date (last value before it), needed only before the third matchday. The page of each club contains its
# rating after every match since the end of 2022. football-data.co.uk name -> address, if it is not the name without spaces
CLUBELO_PAGES <- c(
  "Andorra" = "fc-andorra", "Ath Bilbao" = "athletic-club", "Ath Madrid" = "atletico", "Celta" = "rc-celta",
  "Celta B" = "rc-celta-b", "Ceuta" = "ad-ceuta-fc", "Cultural Leonesa" = "cultural-leonesa", "Espanol" = "Espanyol",
  "La Coruna" = "Depor", "Las Palmas" = "LasPalmas", "Real Madrid" = "realmadrid", "Sociedad B" = "SociedadB",
  "Sp Gijon" = "Gijon", "Vallecano" = "RayoVallecano", "Villarreal B" = "VillarrealB")
clubelo_history <- function(team) {
  page <- if (team %in% names(CLUBELO_PAGES)) CLUBELO_PAGES[[team]] else gsub(" ", "", team)
  html <- paste(readLines(paste0("https://clubelo.com/", page), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  pattern <- '"Date":\\s*"(\\d{4}-\\d{2}-\\d{2})T[^}]*?"Elo":\\s*([0-9.]+)'
  m <- regmatches(html, gregexpr(pattern, html, perl = TRUE))[[1]]
  dplyr::tibble(date = as.Date(sub(pattern, "\\1", m, perl = TRUE)), elo = as.numeric(sub(pattern, "\\2", m, perl = TRUE))) |>
    dplyr::distinct() |>
    dplyr::arrange(date)
}
clubelo_ratings <- function(teams, date = Sys.Date(), pause = 1) {
  elo <- vapply(teams, function(t) {
    Sys.sleep(pause)
    h <- tryCatch(clubelo_history(t), error = function(e) NULL)
    h <- h[h$date < date, ]
    if (is.null(h) || !nrow(h)) NA_real_ else h$elo[which.max(h$date)]
  }, numeric(1))
  if (anyNA(elo)) {
    warning("No ClubElo rating for ", paste(teams[is.na(elo)], collapse = ", "), ": the forecast is made without Elo")
    return(NULL)
  }
  dplyr::tibble(team = teams, elo = unname(elo))
}
