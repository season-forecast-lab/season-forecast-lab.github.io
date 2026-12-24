# Probabilities of the Elo model.   Writes work/elo_<division>.rds
# ClubElo is available to us from December 2022 only, so the validation uses our own Elo rating, computed from all the league
# results since 1993/94 with rules fixed in advance (World Football Elo Ratings): K = 20, home advantage of 100 points and
# goal-difference multiplier. All the teams start at 1500; a team promoted from the third tier starts with the mean rating of the
# teams that were relegated to it at the end of the previous season.
# The coefficients that turn the ratings into strengths are fitted, for each season, to the odds of the previous seasons.
# Optional comparison with ClubElo in 2023/24-2025/26: if data/clubelo.csv exists (team, date, elo; rating after the match of each
# date; it can be built with clubelo_history() of R/data.R).
source("validation/common.R", encoding = "UTF-8")
K_ELO <- 20; HOME_ELO <- 100; CE_SEASONS <- c("2324", "2425", "2526")

RENAME <- c("Villareal" = "Villarreal", "Orense" = "Ourense")
read_results <- function(div, s) {
  if (div == "SP2" && s == "9596") return(NULL)          # this file is a copy of the first division
  d <- suppressWarnings(suppressMessages(read_csv(file.path(DATA, sprintf("%s_%s.csv", div, s)), show_col_types = FALSE,
                                                  col_types = cols(.default = "c"), name_repair = "minimal")))
  d <- d[, !duplicated(names(d)) & names(d) != ""]
  ren <- function(x) ifelse(x %in% names(RENAME), RENAME[x], x)
  d |> filter(!is.na(HomeTeam), !is.na(FTHG), HomeTeam != "") |>
    transmute(date = lubridate::dmy(Date), home = ren(HomeTeam), away = ren(AwayTeam), hg = as.integer(FTHG), ag = as.integer(FTAG), div = div, season = s)
}
goal_multiplier <- function(gd) ifelse(gd <= 1, 1, ifelse(gd == 2, 1.5, ifelse(gd == 3, 1.75, 1.75 + (gd - 3) / 8)))

# Ratings of the teams of a division just before each requested date (requests: season, div, date)
run_elo <- function(results, requests) {
  R <- numeric(0); snaps <- list(); prev <- NULL
  for (s in c(OLD_SEASONS, SEASONS)) {
    d <- results[results$season == s, ]; d <- d[order(d$date), ]
    of <- function(v) unique(c(d$home[d$div == v], d$away[d$div == v]))
    now <- list(SP1 = of("SP1"), SP2 = of("SP2")); all_now <- c(now$SP1, now$SP2)
    if (is.null(prev)) R[all_now] <- 1500 else {
      relegated <- setdiff(prev$SP2, all_now)
      R[setdiff(all_now, c(prev$SP1, prev$SP2))] <- if (length(relegated)) mean(R[relegated]) else 1500
    }
    rq <- requests[requests$season == s, ]; rq <- rq[order(rq$date), ]; k <- 1
    snap <- function(k) snaps[[paste(s, rq$div[k], rq$date[k], sep = "|")]] <<- R[now[[rq$div[k]]]]
    for (m in seq_len(nrow(d))) {
      while (k <= nrow(rq) && rq$date[k] <= d$date[m]) { snap(k); k <- k + 1 }
      i <- d$home[m]; j <- d$away[m]
      E <- 1 / (1 + 10^(-(R[[i]] + HOME_ELO - R[[j]]) / 400))
      W <- if (d$hg[m] > d$ag[m]) 1 else if (d$hg[m] == d$ag[m]) 0.5 else 0
      delta <- K_ELO * goal_multiplier(abs(d$hg[m] - d$ag[m])) * (W - E)
      R[[i]] <- R[[i]] + delta; R[[j]] <- R[[j]] - delta
    }
    while (k <= nrow(rq)) { snap(k); k <- k + 1 }
    prev <- now
  }
  snaps
}

# Coefficients (mu, h, p3, beta_a, beta_d, delta_a, delta_d): cross-entropy without weights or penalty. xh, xa: centred ratings
# of the two teams, in hundreds; fh, fa: reserve teams
START <- c(log(1.1), 0.2, 0, 0, 0, 0, 0)
fit_elo <- function(d, th0 = START) {
  d <- d[!is.na(d$odds_1), ]; ou <- !is.na(d$su); over <- ifelse(ou, 1 - d$su, 0); under <- ifelse(ou, d$su, 0); last <- NULL
  ev <- function(th) {
    if (!is.null(last) && identical(last$p, th)) return(last)
    tr <- tanh(th[3]); lh <- exp(th[1] + th[2] + th[4] * d$xh + th[6] * d$fh - th[5] * d$xa - th[7] * d$fa)
    la <- exp(th[1] + th[4] * d$xa + th[6] * d$fa - th[5] * d$xh - th[7] * d$fh); q <- probs_fast(lh, la, 0.2 * tr, deriv = TRUE)
    u1 <- d$s1 / q$p1; ux <- d$sx / q$px; u2 <- d$s2 / q$p2; uu <- under / q$pu - over / (1 - q$pu)
    gh <- u1 * q$d1h + ux * q$dxh + u2 * q$d2h + uu * q$duh; ga <- u1 * q$d1a + ux * q$dxa + u2 * q$d2a + uu * q$dua
    last <<- list(p = th, f = -sum(d$s1 * log(q$p1) + d$sx * log(q$px) + d$s2 * log(q$p2) + under * log(q$pu) + over * log(1 - q$pu)),
      g = -c(sum(gh + ga), sum(gh), sum(q$K * (u1 - 2 * ux + u2)) * 0.2 * (1 - tr^2), sum(gh * d$xh + ga * d$xa), -sum(gh * d$xa + ga * d$xh),
             sum(gh * d$fh + ga * d$fa), -sum(gh * d$fa + ga * d$fh)))
    last
  }
  suppressWarnings(optim(th0, function(p) ev(p)$f, function(p) ev(p)$g, method = "BFGS", control = list(maxit = 1000, reltol = 1e-12)))$par
}

results <- map_dfr(c(OLD_SEASONS, SEASONS), function(s) bind_rows(read_results("SP1", s), read_results("SP2", s)))
for (division in divisions_arg()) {
  z <- readRDS(work_file("matches", division)); matches <- z$matches; div <- FD_DIVISION[[division]]
  teams <- map(matches, ~ sort(unique(c(.x$home, .x$away))))
  starts <- imap_dfr(matches, ~ .x |> group_by(block) |> summarise(date = min(date)) |> mutate(season = .y, div = div))
  # Centred ratings at the start of each block, for a source rating_at(season, teams, date)
  centred <- function(rating_at) imap(matches, function(m, s) {
    bl <- sort(unique(m$block))
    set_names(map(bl, function(b) { R <- rating_at(s, teams[[s]], min(m$date[m$block == b])); if (anyNA(R)) NULL else (R - mean(R)) / 100 }), bl) })
  rows <- function(xs, seasons) map_dfr(seasons, function(s) {
    m <- matches[[s]]; f <- is_reserve_team(teams[[s]])
    m |> filter(map_lgl(as.character(block), ~ !is.null(xs[[s]][[.x]]))) |>
      mutate(season = s, xh = map2_dbl(block, i, ~ xs[[s]][[as.character(.x)]][.y]), xa = map2_dbl(block, j, ~ xs[[s]][[as.character(.x)]][.y]),
             fh = f[i], fa = f[j]) })
  predictions <- function(s, xs, th) {
    m <- matches[[s]]; f <- is_reserve_team(teams[[s]]); bl <- sort(unique(m$block))
    one <- function(b, k) {
      x <- xs[[s]][[as.character(b)]]
      if (is.null(x) || is.null(th) || !length(k)) return(matrix(NA_real_, length(k), 2))
      q <- list(mu = th[1], h = th[2], rho = 0.2 * tanh(th[3]), a = th[4] * x + th[6] * f, d = th[5] * x + th[7] * f)
      p <- predict_matches(q, m[k, ]); cbind(p$p1, p$px)
    }
    list(later = do.call(rbind, map(bl, ~ one(.x, which(m$block > .x)))), own = do.call(rbind, map(bl, ~ one(.x, which(m$block == .x)))))
  }
  snaps <- run_elo(results, starts)
  xs <- centred(function(s, t, date) snaps[[paste(s, div, date, sep = "|")]][t]); fr <- rows(xs, SEASONS)
  th <- list(); last <- START                                # each fit starts from the solution of the previous season
  for (s in SEASONS) th[s] <- list(if (s == SEASONS[1]) NULL else (last <- fit_elo(fr[fr$season < s, ], last)))
  pred <- list(own = map(set_names(SEASONS), ~ predictions(.x, xs, th[[.x]])))

  if (file.exists("data/clubelo.csv")) {
    ce <- read_csv("data/clubelo.csv", show_col_types = FALSE)
    xc <- centred(function(s, t, date) {
      if (!s %in% CE_SEASONS) return(rep(NA_real_, length(t)))
      map_dbl(t, function(e) { h <- ce[ce$team == e & ce$date < date, ]; if (nrow(h)) h$elo[which.max(h$date)] else NA_real_ }) })
    fc <- rows(xc, CE_SEASONS); th_all <- fit_elo(fc)
    pred$clubelo_all <- map(set_names(SEASONS), ~ predictions(.x, xc, if (.x %in% CE_SEASONS) th_all))         # coefficients: three seasons
    pred$clubelo_previous <- map(set_names(SEASONS), function(s) { ant <- CE_SEASONS[CE_SEASONS < s]           # ... and previous ones only
      predictions(s, xc, if (s %in% CE_SEASONS && length(ant)) fit_elo(fc[fc$season %in% ant, ])) })
  }
  saveRDS(list(pred = pred, coef = th), work_file("elo", division))
  message(DIVISIONS[[division]]$name, ": Elo model ready", if (length(pred) > 1) " (with ClubElo)")
}
