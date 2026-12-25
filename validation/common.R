# Shared by the validation scripts: settings, seasons and a fast version of the simulation of R/model.R:
#   simulate_fast()  = simulate_season() for several sizes of the strength change at once, with the same random numbers and
#                      ties broken at random
suppressPackageStartupMessages({ library(tidyverse); library(parallel) })
source("R/model.R", encoding = "UTF-8"); source("R/data.R", encoding = "UTF-8"); source("R/matchdays.R", encoding = "UTF-8")

WORK <- "work"; dir.create(WORK, showWarnings = FALSE)       # intermediate results (not in the repository)
DATA <- "data/football-data"                                 # downloaded files (not in the repository)
CORES <- as.integer(Sys.getenv("CORES", max(1, min(12, detectCores() - 2))))
SEASONS <- sprintf("%02d%02d", 5:25, 6:26)                   # seasons with odds: 2005/06 ("0506") - 2025/26
EVAL <- SEASONS[SEASONS >= "0809"]                           # evaluated seasons; the previous ones are used for selection only
OLD_SEASONS <- c("9394", "9495", "9596", "9697", "9798", "9899", "9900", "0001", "0102", "0203", "0304", "0405")   # Elo only
season_label <- function(s) paste0("20", substr(s, 1, 2), "/", substr(s, 3, 4))
is_reserve_team <- function(team) grepl(" B$", team)
work_file <- function(name, division = NULL) file.path(WORK, paste0(c(name, division), collapse = "_") |> paste0(".rds"))
divisions_arg <- function() { a <- commandArgs(TRUE); if (length(a)) a else names(DIVISIONS) }

# Results of a downloaded file, with the old spellings of the names unified (Elo rating and goal-based model)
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

# A cluster whose workers have loaded this file
start_cluster <- function(n = CORES) {
  cl <- makeCluster(n)
  clusterCall(cl, function(d) { setwd(d); source("validation/common.R", encoding = "UTF-8"); NULL }, getwd())
  cl
}

# Blocks: rounds Friday-Monday and Tuesday-Thursday, the days on which the odds are collected
add_blocks <- function(m) { r <- round_start(m$date); m$block <- match(r, sort(unique(r))); m }

# Points won by each of the n teams in the matches m (i, j, res)
points_won <- function(m, n) {
  tabulate(m$i[m$res == "1"], n) * 3 + tabulate(m$i[m$res == "X"], n) + tabulate(m$j[m$res == "2"], n) * 3 + tabulate(m$j[m$res == "X"], n)
}

# Standard deviation of the strength change of each team; R: its remaining matches with change
change_sd <- function(R, drift, early_sd) sqrt(early_sd^2 + drift^2 * (R + 1) * (2 * R + 1) / (6 * pmax(R, 1)))

# p1, px, i, j: pending matches; changes: TRUE if the match is affected by the strength change; q: rho and starting goal rates;
# sds: matrix teams x variants (a column of zeros = no change). One row per team and variant: 90% interval of the points and range of positions,
# share of the simulations inside each one (points and positions are whole numbers) and probability of each zone.
simulate_fast <- function(p1, px, i, j, changes, q, points, sds, reserve, zones, n_relegated, n_sim = 4000, chunk = 500, h = 0.01) {
  n <- length(points); n_m <- length(p1); V <- ncol(sds); k <- seq_len(n)
  M <- replicate(V, matrix(0, n, n_sim), simplify = FALSE)
  grid <- seq(-1.5, 1.5, by = h); ng <- length(grid); cd <- which(changes); n_cd <- length(cd)
  if (n_cd) {
    l <- goal_rates(q, i[cd], j[cd]); li <- implied_rates(p1[cd], 1 - p1[cd] - px[cd], q$rho, l$lh, l$la)
    g <- probs_fast(rep(li$lh, ng) * exp(rep(grid, each = n_cd) / 2), rep(li$la, ng) * exp(-rep(grid, each = n_cd) / 2), q$rho)
    P1 <- g$p1; P12 <- g$p1 + g$px
  }
  id <- as.integer(factor(c(i, j), levels = k))
  add_up <- function(x12, x1) {      # points: home x12 + 2 x1; away 3 - 2 x12 - x1
    m <- rowsum(rbind(x12 + 2 * x1, 3 - 2 * x12 - x1), id); s <- matrix(0, n, ncol(m)); s[as.integer(rownames(m)), ] <- m; s }
  done <- 0
  while (done < n_sim) {
    S <- min(chunk, n_sim - done); col <- done + seq_len(S)
    U <- matrix(stats::runif(n_m * S), n_m); Z <- matrix(stats::rnorm(n * S), n)
    X1 <- (U < p1) + 0; X12 <- (U < p1 + px) + 0
    Zi <- Z[i[cd], , drop = FALSE]; Zj <- Z[j[cd], , drop = FALSE]; Uc <- U[cd, , drop = FALSE]
    for (v in seq_len(V)) {
      x1 <- X1; x12 <- X12
      if (n_cd && any(sds[, v] > 0)) {
        D <- Zi * sds[i[cd], v] - Zj * sds[j[cd], v]
        g <- round((D + 1.5) / h); g[g < 0] <- 0; g[g > ng - 1] <- ng - 1
        g <- seq_len(n_cd) + n_cd * g
        x1[cd, ] <- Uc < P1[g]; x12[cd, ] <- Uc < P12[g]
      }
      M[[v]][, col] <- add_up(x12, x1)
    }
    done <- done + S
  }
  lot <- matrix(stats::runif(n * n_sim), n) / 10; cc <- rep(seq_len(n_sim), each = n); reserves <- which(reserve)
  do.call(rbind, lapply(seq_len(V), function(v) {
    pts <- M[[v]] + points
    pos <- integer(n * n_sim); pos[order(cc, -(pts + lot), method = "radix")] <- rep(k, n_sim); pos <- matrix(pos, n)
    up <- pos; for (f in reserves) up <- up - (rep(pos[f, ], each = n) < pos)
    up <- matrix(up, n); if (length(reserves)) up[reserves, ] <- NA
    pz <- sapply(zones, function(z) rowMeans(up >= z[1] & up <= z[2]))
    qq <- apply(pts, 1, stats::quantile, c(0.05, 0.95), names = FALSE)
    ps <- apply(pos, 1, stats::quantile, c(0.05, 0.95), names = FALSE, type = 1)
    data.frame(k = k, v = v, p05 = qq[1, ], p95 = qq[2, ], pos05 = ps[1, ], pos95 = ps[2, ], share_points = rowMeans(pts >= qq[1, ] & pts <= qq[2, ]),
               share_positions = rowMeans(pos >= ps[1, ] & pos <= ps[2, ]), pz, relegation = rowMeans(pos > n - n_relegated))
  }))
}

# Mean of x with a 95% interval from a bootstrap of whole seasons. Every forecast has the same weight; if x has one mean per season, size
# is the number of forecasts of each season
bootstrap_seasons <- function(season, x, size = rep(1, length(x))) {
  s <- tapply(x * size, season, sum); m <- tapply(size, season, sum); set.seed(1)
  bs <- replicate(4000, { k <- sample(length(s), replace = TRUE); sum(s[k]) / sum(m[k]) })
  tibble(dif = sum(s) / sum(m), low = quantile(bs, 0.025), high = quantile(bs, 0.975), better = sum(s < 0), n = length(s))
}
interval_score <- function(low, high, y) (high - low) + 20 * pmax(low - y, 0) + 20 * pmax(y - high, 0)     # level 90%

# Candidate rules for the intervals: sigma_0 as a function of J (NULL = no strength change)
steps <- function(a, b = 0, c = 0) function(J) ifelse(J < 3, a, ifelse(J < 10, b, ifelse(J < 20, c, 0)))
RULES <- list("no change" = NULL, "drift, s0 = 0" = function(J) 0 * J, "s0 = 0.05" = function(J) 0 * J + 0.05,
  "s0 = 0.10" = function(J) 0 * J + 0.10, "s0 = 0.15" = function(J) 0 * J + 0.15, "0.15 (J<10)" = steps(.15, .15, 0),
  "0.15 (J<10), 0.10 (J<20)" = steps(.15, .15, .10),
  "0.15/0.10/0.05 (J<10/15/20)" = function(J) ifelse(J < 10, 0.15, ifelse(J < 15, 0.10, ifelse(J < 20, 0.05, 0))),
  "0.20 (J<3), 0.15 (J<10), 0.10 (J<20)" = steps(.20, .15, .10), "0.20 (J<10), 0.10 (J<20)" = steps(.20, .20, .10),
  "0.15 (J<20)" = steps(.15, .15, .15), "0.10 (J<20)" = steps(.10, .10, .10), "0.25 (J<10), 0.15 (J<20)" = steps(.25, .25, .15))
