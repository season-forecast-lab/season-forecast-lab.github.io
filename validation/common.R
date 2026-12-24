# Shared by the validation scripts: settings, seasons and fast versions of the functions of R/model.R (same model):
#   probs_fast()     = outcome_probs(), with the Poisson probabilities by recurrence and optional derivatives
#   fit_fast()       = fit_market() with analytical gradient; optionally with squared error instead of cross-entropy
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

# Dixon-Coles correction: as PH0 * lh = PH1 and PA0 * la = PA1, the four terms are +-rho * K with K = PH1 * PA1
probs_fast <- function(lh, la, rho, deriv = FALSE) {
  ph <- exp(-lh); pa <- exp(-la)
  p1 <- px <- C <- numeric(length(lh))
  if (deriv) { d1h <- d1a <- dxh <- dxa <- dC <- numeric(length(lh)) }
  PH <- PA <- vector("list", 3)
  for (x in 0:MAX_GOALS) {
    if (x > 0) { ph <- ph * lh / x; pa <- pa * la / x }
    if (x < 3) { PH[[x + 1]] <- ph; PA[[x + 1]] <- pa }
    p1 <- p1 + ph * C; b <- ph * pa; px <- px + b
    if (deriv) {
      d1h <- d1h + ph * (x - lh) * C; d1a <- d1a + ph * dC
      dxh <- dxh + b * (x - lh); dxa <- dxa + b * (x - la)
      dC <- dC + pa * (x - la)
    }
    C <- C + pa
  }
  K <- PH[[2]] * PA[[2]]
  r <- list(p1 = p1 + rho * K, px = px - 2 * rho * K, p2 = 1 - p1 - px + rho * K)
  if (!deriv) return(r)
  s2 <- PA[[1]] + PA[[2]]; s3 <- s2 + PA[[3]]
  r$pu <- PH[[1]] * s3 + PH[[2]] * s2 + PH[[3]] * PA[[1]]        # fewer than 2.5 goals
  da <- list(PA[[1]] * (0 - la), PA[[2]] * (1 - la), PA[[3]] * (2 - la))
  Kh <- K * (1 - lh); Ka <- K * (1 - la)
  c(r, list(K = K, d1h = d1h + rho * Kh, d1a = d1a + rho * Ka, dxh = dxh - 2 * rho * Kh, dxa = dxa - 2 * rho * Ka,
            d2h = -d1h - dxh + rho * Kh, d2a = -d1a - dxa + rho * Ka,
            duh = PH[[1]] * (0 - lh) * s3 + PH[[2]] * (1 - lh) * s2 + PH[[3]] * (2 - lh) * PA[[1]],
            dua = PH[[1]] * (da[[1]] + da[[2]] + da[[3]]) + PH[[2]] * (da[[1]] + da[[2]]) + PH[[3]] * da[[1]]))
}

# m: i, j, date, s1, sx, s2 (market probabilities without margin) and su (probability of fewer than 2.5 goals; may be NA)
fit_fast <- function(m, ref_date, xi, n, eta = ETA, p0 = NULL, reltol = 1e-10, squared = FALSE) {
  m <- m[!is.na(m$s1), ]; i <- m$i; j <- m$j
  w <- exp(-xi * pmax(0, as.numeric(ref_date - m$date)))
  ou <- !is.na(m$su); under <- ifelse(ou, m$su, 0); over <- ifelse(ou, 1 - m$su, 0)
  k <- seq_len(n); zero <- numeric(n); last <- NULL
  evaluate <- function(p) {
    if (!is.null(last) && identical(last$p, p)) return(last)
    a <- p[3 + k]; d <- p[3 + n + k]; tr <- tanh(p[3])
    lh <- exp(p[1] + p[2] + a[i] - d[j]); la <- exp(p[1] + a[j] - d[i])
    q <- probs_fast(lh, la, 0.2 * tr, deriv = TRUE)
    if (squared) {
      f <- sum(w * ((m$s1 - q$p1)^2 + (m$sx - q$px)^2 + (m$s2 - q$p2)^2 + 2 * ou * (under - q$pu)^2)) + eta * sum(a^2 + d^2)
      u1 <- 2 * w * (m$s1 - q$p1); ux <- 2 * w * (m$sx - q$px); u2 <- 2 * w * (m$s2 - q$p2); uu <- 4 * w * ou * (under - q$pu)
    } else {
      f <- -sum(w * (m$s1 * log(q$p1) + m$sx * log(q$px) + m$s2 * log(q$p2) + under * log(q$pu) + over * log(1 - q$pu))) +
        eta * sum(a^2 + d^2)
      u1 <- w * m$s1 / q$p1; ux <- w * m$sx / q$px; u2 <- w * m$s2 / q$p2; uu <- w * (under / q$pu - over / (1 - q$pu))
    }
    gh <- u1 * q$d1h + ux * q$dxh + u2 * q$d2h + uu * q$duh
    ga <- u1 * q$d1a + ux * q$dxa + u2 * q$d2a + uu * q$dua
    gr <- sum(q$K * (u1 - 2 * ux + u2)) * 0.2 * (1 - tr^2)
    g_att <- rowsum(c(gh, ga, zero), c(i, j, k))[, 1]; g_def <- rowsum(c(gh, ga, zero), c(j, i, k))[, 1]
    last <<- list(p = p, f = f, g = c(-sum(gh) - sum(ga), -sum(gh), -gr, -g_att + 2 * eta * a, g_def + 2 * eta * d))
    last
  }
  # rho = 0.2 tanh(p3): if p3 saturates (it happens with a single matchday) its gradient is 0 and a warm start would stay at
  # rho = +-0.2. Hence p3 is limited at the start and, if it ends saturated, the fit is repeated from 0
  run <- function(p) optim(p, function(p) evaluate(p)$f, function(p) evaluate(p)$g, method = "BFGS", control = list(maxit = 1000, reltol = reltol))
  if (!is.null(p0)) p0[3] <- max(-0.5, min(0.5, p0[3]))
  o <- run(if (is.null(p0)) start_values(n) else p0)
  if (abs(o$par[3]) > 2) { p <- o$par; p[3] <- 0; o2 <- run(p); if (o2$value < o$value) o <- o2 }
  unpack(o$par, n)
}

# Standard deviation of the strength change of each team; R: its remaining matches with change
change_sd <- function(R, drift, early_sd) sqrt(early_sd^2 + drift^2 * (R + 1) * (2 * R + 1) / (6 * pmax(R, 1)))

# p1, px, i, j: pending matches; changes: TRUE if the match is affected by the strength change; q: rho and starting goal rates;
# sds: matrix teams x variants (a column of zeros = no change). One row per team and variant.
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
    data.frame(k = k, v = v, p05 = qq[1, ], p95 = qq[2, ], pz, relegation = rowMeans(pos > n - n_relegated))
  }))
}

# Mean difference with a 95% interval from a bootstrap of whole seasons
bootstrap_seasons <- function(season, x) {
  s <- tapply(x, season, mean); set.seed(1); bs <- replicate(4000, mean(sample(s, replace = TRUE)))
  tibble(dif = mean(x), low = quantile(bs, 0.025), high = quantile(bs, 0.975), better = sum(s < 0), n = length(s))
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
