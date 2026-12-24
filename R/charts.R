# Charts and table of the forecast page. Narrow format, meant to be read on a phone: 5.6 inches wide at 232 dpi.

WIDTH <- 5.6
DPI <- 232
BLUE <- "#1F6FB2"

# Team names of football-data.co.uk -> names shown
DISPLAY_NAMES <- c(
  "Alaves" = "Alavés", "Alcorcon" = "Alcorcón", "Almeria" = "Almería", "Ath Bilbao" = "Athletic Club",
  "Ath Madrid" = "Atlético Madrid", "Cadiz" = "Cádiz", "Castellon" = "Castellón", "Cordoba" = "Córdoba",
  "Espanol" = "Espanyol", "La Coruna" = "Deportivo", "Leganes" = "Leganés", "Malaga" = "Málaga",
  "Mirandes" = "Mirandés", "Santander" = "Racing", "Sociedad" = "Real Sociedad", "Sociedad B" = "Real Sociedad B",
  "Sp Gijon" = "Sporting Gijón", "Vallecano" = "Rayo Vallecano")
display_name <- function(x) unname(ifelse(x %in% names(DISPLAY_NAMES), DISPLAY_NAMES[x], x))

# Zones of the chart: last position of the two upper zones (reserve teams skipped)
CHART_ZONES <- list(first = c("Champions League" = 4, "Europa League" = 6),
                    second = c("Direct promotion" = 2, "Play-off" = 6))
# Zones of the table: column of the forecast -> heading
TABLE_ZONES <- list(first = c(title = "Title", top4 = "Top 4", relegation = "Relegation"),
                    second = c(promotion = "Direct promotion", playoff = "Play\u2011off", relegation = "Relegation"))

chart_theme <- function() {
  ggplot2::theme_minimal(base_size = 15) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), plot.title.position = "plot",
                   plot.title = ggplot2::element_text(face = "bold", size = 16),
                   plot.subtitle = ggplot2::element_text(size = 13.5, colour = "grey20"),
                   legend.position = "top", legend.margin = ggplot2::margin(), legend.box.spacing = ggplot2::unit(6, "pt"),
                   legend.text = ggplot2::element_text(size = 13),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}

# Matches brought forward from a matchday not played yet: number for each team
n_early <- function(m, teams, n_teams) {
  day <- assign_matchdays(m, n_teams)
  a <- m[attr(day, "early"), ]
  vapply(teams, function(t) sum(a$home == t | a$away == t), integer(1), USE.NAMES = FALSE)
}

# Current points, expected final points and 90% prediction interval of each team
points_chart <- function(forecast, m, division) {
  div <- DIVISIONS[[division]]; upper <- CHART_ZONES[[division]]; n <- nrow(forecast)
  zones <- c(names(upper), "Relegation")
  matchdays <- max(forecast$played - n_early(m, forecast$team, n))
  left <- 2 * (n - 1) - matchdays
  d <- forecast |>
    dplyr::arrange(dplyr::desc(expected)) |>
    dplyr::mutate(pos = dplyr::row_number(), row = n + 1 - pos, reserve = team %in% div$reserves,
                  pos_zone = ifelse(reserve, NA, cumsum(!reserve)),
                  zone = factor(dplyr::case_when(pos_zone <= upper[1] ~ zones[1], pos_zone <= upper[2] ~ zones[2],
                                                 pos > n - div$n_relegated ~ "Relegation"), levels = zones),
                  # A team with a match more or fewer than the matchdays played: "26 (-1)"
                  dif = played - matchdays, label = paste0(points, ifelse(dif == 0, "", sprintf(" (%+d)", as.integer(dif)))),
                  name = paste0(display_name(team), "<span style='color:#8C8C8C'> ", pos, "</span>"))
  uneven <- any(d$dif != 0)
  x_max <- max(d$p95) + 16
  ticks <- seq(0, 120, 20); ticks <- ticks[ticks <= x_max - 5]
  half <- round(stats::median((d$p95 - d$p05) / 2))
  plural <- function(k, s) paste0(k, " ", s, if (k == 1) "" else "s")
  subtitle <- paste0("\u25CB points after ", plural(matchdays, "matchday"),
                     if (uneven) "; (\u00B11): one match more or fewer",
                     "\n\u25CF expected final points, in bold", if (left > 0) paste0(" (", left, " to go)"),
                     "\nbar: 90% prediction interval", if (half >= 1) paste0(" (about \u00B1", plural(half, "point"), ")"))
  ggplot2::ggplot(d, ggplot2::aes(y = row)) +
    ggplot2::geom_rect(data = dplyr::filter(d, !is.na(zone)), ggplot2::aes(ymin = row - 0.5, ymax = row + 0.5, fill = zone),
                       xmin = -Inf, xmax = Inf) +
    ggplot2::geom_vline(xintercept = ticks, colour = "grey90", linewidth = 0.4) +
    ggplot2::geom_segment(ggplot2::aes(x = points, xend = expected, yend = row), colour = "grey80", linewidth = 0.5) +
    ggplot2::geom_segment(ggplot2::aes(x = p05, xend = p95, yend = row), colour = BLUE, alpha = 0.28, linewidth = 3.2,
                          lineend = "round") +
    ggplot2::geom_point(ggplot2::aes(x = points), shape = 21, fill = "white", colour = "grey40", size = 2.6, stroke = 0.8) +
    ggplot2::geom_text(ggplot2::aes(x = points, label = sub("-", "\u2212", label)), hjust = 1, nudge_x = -2.2, size = 4.5,
                       colour = "grey35") +
    ggplot2::geom_point(ggplot2::aes(x = expected), colour = BLUE, size = 3.8) +
    ggplot2::geom_text(ggplot2::aes(x = p95, label = round(expected)), hjust = 0, nudge_x = 2.2, size = 5.1,
                       fontface = "bold", colour = "grey15") +
    ggplot2::scale_fill_manual(values = stats::setNames(c("#E2F0E3", "#EDF1F5", "#F8E4E1"), zones), name = NULL) +
    ggplot2::scale_y_continuous(breaks = d$row, labels = d$name, expand = c(0, 0), limits = c(0.5, n + 0.5)) +
    ggplot2::scale_x_continuous(limits = c(min(d$points) - if (uneven) 20 else 10, x_max), breaks = ticks, expand = c(0, 0)) +
    ggplot2::labs(title = paste("Expected final points in", div$name), subtitle = subtitle, x = "Points", y = NULL) +
    chart_theme() +
    ggplot2::theme(axis.text.y.left = ggtext::element_markdown(colour = "grey25", size = 14, hjust = 1),
                   axis.text.x = ggplot2::element_text(size = 13), legend.location = "plot",
                   legend.justification = "right", legend.key.size = ggplot2::unit(0.9, "lines"))
}
points_height <- function(n) 1.7 + 0.3 * n

# Results by matchday: one row per team (order of the expected points) and one cell per matchday. The symbols are drawn with
# strokes, so that they do not depend on the fonts installed. Only the last `max_col` columns, including the one with the
# matches brought forward ("Early")
RESULT_COLOURS <- c(Won = "#3A9A5B", Drawn = "#9E9E9E", Lost = "#D2504A", `Not played yet` = "white")
STROKES <- data.frame(
  result = c(rep("Won", 3), rep("Drawn", 4), rep("Lost", 4)),
  stroke = c(1, 1, 1, 1, 1, 2, 2, 1, 1, 2, 2),
  dx = c(-0.20, -0.06, 0.20, -0.17, 0.17, -0.17, 0.17, -0.15, 0.15, -0.15, 0.15),
  dy = c(0.00, -0.15, 0.18, 0.07, 0.07, -0.07, -0.07, -0.15, 0.15, 0.15, -0.15))
result_key <- function(data, params, size) {
  s <- STROKES[STROKES$result == names(RESULT_COLOURS)[match(data$fill, RESULT_COLOURS)], ]
  grid::grobTree(
    grid::rectGrob(width = 0.86, height = 0.86, gp = grid::gpar(fill = data$fill, col = data$colour, lwd = 1)),
    if (nrow(s)) grid::polylineGrob(x = 0.5 + s$dx, y = 0.5 + s$dy, id = s$stroke,
                                    gp = grid::gpar(col = "white", lwd = 2.4, lineend = "round", linejoin = "round")))
}
results_chart <- function(forecast, m, division, max_col = 14) {
  n <- nrow(forecast)
  teams <- rev(dplyr::arrange(forecast, dplyr::desc(expected))$team)     # from bottom to top
  day <- assign_matchdays(m, n)
  m$day <- as.vector(day)
  early <- sort(unique(m$day[attr(day, "early")]))
  last <- max(m$day) - length(early)
  from <- max(1, last - (max_col - length(early)) + 1)
  has_early <- length(early) > 0
  res <- dplyr::bind_rows(dplyr::transmute(m, team = home, day, dif = hg - ag), dplyr::transmute(m, team = away, day, dif = ag - hg))
  cells <- tidyr::expand_grid(team = teams, day = c(seq(from, last), early)) |>
    dplyr::left_join(res, by = c("team", "day")) |>
    dplyr::filter(!(day %in% early & is.na(dif))) |>
    dplyr::mutate(x = day - from + 1 + 0.35 * (day %in% early), y = match(team, teams),
                  result = factor(dplyr::case_when(is.na(dif) ~ "Not played yet", dif > 0 ~ "Won", dif == 0 ~ "Drawn", TRUE ~ "Lost"),
                                  levels = names(RESULT_COLOURS)))
  strokes <- dplyr::inner_join(cells, STROKES, by = "result", relationship = "many-to-many")
  heads <- dplyr::distinct(cells, day, x) |>
    dplyr::mutate(text = ifelse(day %in% early, "Early", day), size = ifelse(day %in% early, 3.5, 4.4))
  ggplot2::ggplot(cells, ggplot2::aes(x, y)) +
    ggplot2::geom_tile(ggplot2::aes(fill = result, colour = result), width = 0.86, height = 0.86, linewidth = 0.6,
                       key_glyph = result_key) +
    ggplot2::geom_path(data = strokes, ggplot2::aes(x + dx, y + dy, group = paste(team, day, stroke)), colour = "white",
                       linewidth = 1.3, lineend = "round", linejoin = "round") +
    ggplot2::geom_text(data = heads, ggplot2::aes(y = n + 1, label = text, size = I(size)), colour = "grey35") +
    ggplot2::annotate("text", x = 0.3, y = n + 1, label = "Matchday", hjust = 1, size = 4.4, colour = "grey35") +
    ggplot2::scale_fill_manual(values = RESULT_COLOURS, name = NULL, drop = TRUE) +
    ggplot2::scale_colour_manual(values = c(Won = "white", Drawn = "white", Lost = "white", `Not played yet` = "grey70"),
                                 name = NULL, drop = TRUE) +
    ggplot2::scale_y_continuous(breaks = seq_len(n), labels = display_name(teams)) +
    ggplot2::coord_cartesian(xlim = c(0.5, max_col + 0.5 + 0.35 * has_early), ylim = c(0.5, n + 1.5), expand = FALSE, clip = "off") +
    ggplot2::labs(title = paste("Latest results in", DIVISIONS[[division]]$name), x = NULL, y = NULL) +
    chart_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.text.y = ggplot2::element_text(colour = "grey25", size = 14),
                   legend.location = "plot", legend.justification = "left", legend.key.size = ggplot2::unit(1.1, "lines"))
}
results_height <- function(n, max_col = 14) 0.9 + (n + 1) * (WIDTH - 1.85) / max_col

# Probabilities: one decimal below 1% and above 99%, none otherwise
fmt_prob <- function(p) {
  x <- round(100 * p, 1)
  dplyr::case_when(is.na(p) ~ "\u2013", x == 0 ~ "0%", x == 100 ~ "100%", p < 0.01 | p > 0.99 ~ sprintf("%.1f%%", 100 * p),
                   TRUE ~ paste0(round(100 * p), "%"))
}

# HTML table: range of positions in 90% of the simulated seasons and probability of each zone
forecast_table <- function(forecast, division) {
  div <- DIVISIONS[[division]]; zones <- TABLE_ZONES[[division]]
  d <- dplyr::arrange(forecast, dplyr::desc(expected))
  range <- ifelse(d$pos05 == d$pos95, d$pos05, paste0(d$pos05, "\u2013", d$pos95))
  row <- function(k) paste0("<tr", if (d$team[k] %in% div$reserves) " class=\"reserve\"", "><th scope=\"row\">", display_name(d$team[k]),
                            "</th><td>", range[k], "</td>", paste0("<td>", fmt_prob(unlist(d[k, names(zones)])), "</td>", collapse = ""), "</tr>")
  paste0("<table class=\"forecast\"><caption>Final position in ", div$name, "</caption><thead><tr><th scope=\"col\">Team</th>",
         "<th scope=\"col\">Positions (90%)</th>", paste0("<th scope=\"col\">", zones, "</th>", collapse = ""), "</tr></thead><tbody>",
         paste(vapply(seq_len(nrow(d)), row, ""), collapse = "\n"), "</tbody></table>",
         if (any(d$team %in% div$reserves)) "<p class=\"note\">Grey: reserve teams, which cannot be promoted.</p>")
}
