# Downloads the files of football-data.co.uk that are missing in data/football-data/ (two divisions, 1993/94-2025/26) and prepares
# the matches of the 21 seasons with odds, with the bookmakers' margin removed.   Writes work/matches_<division>.rds
source("validation/common.R", encoding = "UTF-8")

dir.create(DATA, showWarnings = FALSE, recursive = TRUE)
for (s in c(OLD_SEASONS, SEASONS)) for (d in FD_DIVISION) {
  f <- file.path(DATA, sprintf("%s_%s.csv", d, s))
  if (!file.exists(f)) { download.file(sprintf(FD_URL, s, d), f, mode = "wb", quiet = TRUE); Sys.sleep(1) }
}

for (d in names(DIVISIONS)) {
  n <- DIVISIONS[[d]]$n_teams
  matches <- map(set_names(SEASONS), function(s) {
    m <- read_football_data(file.path(DATA, sprintf("%s_%s.csv", FD_DIVISION[[d]], s)))
    teams <- sort(unique(c(m$home, m$away))); stopifnot(length(teams) == n, nrow(m) == n * (n - 1))
    p <- remove_margin_shin(m$odds_1, m$odds_x, m$odds_2); u <- 1 / m$odds_under; o <- 1 / m$odds_over
    add_blocks(m) |> mutate(s1 = p[, 1], sx = p[, 2], s2 = p[, 3], su = u / (u + o), i = match(home, teams), j = match(away, teams), row = row_number())
  })
  stopifnot(all(map_lgl(matches, ~ !is.unsorted(.x$block))))
  # Order of the predictions: for each block b, the matches of the later blocks (`later`) and of the block itself (`own`); J is
  # the number of matchdays played before b
  index <- map(matches, function(m) { f <- function(op) map_dfr(sort(unique(m$block)), function(b)
      tibble(b = b, J = sum(m$block < b) / (n / 2), row = m$row[op(m$block, b)])); list(later = f(`>`), own = f(`==`)) })
  saveRDS(list(matches = matches, index = index, n = n), work_file("matches", d))
  message(DIVISIONS[[d]]$name, ": ", sum(map_int(matches, nrow)), " matches, ", sum(map_int(matches, ~ sum(is.na(.x$s1)))), " without odds, ",
          sum(map_int(matches, ~ n_distinct(.x$block))), " blocks")
}
