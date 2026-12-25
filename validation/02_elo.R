# Probabilities of the *Elo* model (Section 4.2).   Writes work/elo_<division>.rds
# ClubElo is available to us from December 2022 only, so the model uses our own Elo rating, computed from all the league
# results since 1993/94 with rules fixed in advance (World Football Elo Ratings): K = 20, home advantage of 100 points and
# goal-difference multiplier. All the teams start at 1500; a team promoted from the third tier starts with the mean rating of the
# teams that were relegated to it at the end of the previous season.
# For comparison, the ordered logit of Hvattum and Arntzen (2010) with the difference of the same ratings, fitted to the results of the previous seasons.
# The coefficients that turn the ratings into strengths are fitted before every block to the odds of the season in progress and of the
# previous one, with the time decay of the *Market* model (XI). The longer memory XI_START of the first matchdays is not needed here.
source("validation/common.R", encoding = "UTF-8")
K_ELO <- 20; HOME_ELO <- 100
NO_SECOND <- c("9394", "9495", "9596")   # the second-division files of the source for these seasons repeat those of the first division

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

# Coefficients (mu, h, p3, beta_a, beta_d): cross-entropy with weights w and without penalty. xh, xa: centred ratings of the two
# teams, in hundreds
START <- c(log(1.1), 0.2, 0, 0, 0)
fit_elo <- function(d, w, th0 = START) {
  ou <- !is.na(d$su); over <- ifelse(ou, 1 - d$su, 0); under <- ifelse(ou, d$su, 0); last <- NULL
  ev <- function(th) {
    if (!is.null(last) && identical(last$p, th)) return(last)
    tr <- tanh(th[3]); lh <- exp(th[1] + th[2] + th[4] * d$xh - th[5] * d$xa); la <- exp(th[1] + th[4] * d$xa - th[5] * d$xh)
    q <- probs_fast(lh, la, 0.2 * tr, deriv = TRUE)
    u1 <- w * d$s1 / q$p1; ux <- w * d$sx / q$px; u2 <- w * d$s2 / q$p2; uu <- w * (under / q$pu - over / (1 - q$pu))
    gh <- u1 * q$d1h + ux * q$dxh + u2 * q$d2h + uu * q$duh; ga <- u1 * q$d1a + ux * q$dxa + u2 * q$d2a + uu * q$dua
    last <<- list(p = th, f = -sum(w * (d$s1 * log(q$p1) + d$sx * log(q$px) + d$s2 * log(q$p2) + under * log(q$pu) + over * log(1 - q$pu))),
      g = -c(sum(gh + ga), sum(gh), sum(q$K * (u1 - 2 * ux + u2)) * 0.2 * (1 - tr^2), sum(gh * d$xh + ga * d$xa), -sum(gh * d$xa + ga * d$xh)))
    last
  }
  suppressWarnings(optim(th0, function(p) ev(p)$f, function(p) ev(p)$g, method = "BFGS", control = list(maxit = 1000, reltol = 1e-12)))$par
}

# Ordered logit: thresholds t1 and t1 + exp(t2) and coefficient t3 of the difference of ratings; probabilities (home win, draw, away win)
logit_probs <- function(t, x) { p2 <- plogis(t[1] - t[3] * x); p2x <- plogis(t[1] + exp(t[2]) - t[3] * x); cbind(1 - p2x, p2x - p2, p2) }
fit_logit <- function(d) optim(c(-0.9, 0.2, 0.5), function(t) { p <- logit_probs(t, d$xh - d$xa); -sum(log(ifelse(d$res == "1", p[, 1], ifelse(d$res == "X", p[, 2], p[, 3])))) },
                               method = "BFGS", control = list(maxit = 1000, reltol = 1e-12))$par

results <- map_dfr(c(OLD_SEASONS, SEASONS), function(s) bind_rows(read_results("SP1", s), if (!s %in% NO_SECOND) read_results("SP2", s)))
for (division in divisions_arg()) {
  z <- readRDS(work_file("matches", division)); matches <- z$matches; div <- FD_DIVISION[[division]]
  teams <- map(matches, ~ sort(unique(c(.x$home, .x$away))))
  starts <- imap_dfr(matches, ~ .x |> group_by(block) |> summarise(date = min(date)) |> mutate(season = .y, div = div))
  # Centred ratings at the start of each block, for a source rating_at(season, teams, date)
  centred <- function(rating_at) imap(matches, function(m, s) {
    bl <- sort(unique(m$block))
    set_names(map(bl, function(b) { R <- rating_at(s, teams[[s]], min(m$date[m$block == b])); if (anyNA(R)) NULL else (R - mean(R)) / 100 }), bl) })
  snaps <- run_elo(results, starts); xs <- centred(function(s, t, date) snaps[[paste(s, div, date, sep = "|")]][t])
  # Matches with odds; each one with the ratings of the two teams before its block
  odds <- map_dfr(SEASONS, function(s) {
    m <- filter(matches[[s]], !is.na(s1))
    mutate(m, season = s, xh = map2_dbl(block, i, ~ xs[[s]][[as.character(.x)]][.y]), xa = map2_dbl(block, j, ~ xs[[s]][[as.character(.x)]][.y])) })
  # Fits of a season, and probabilities (home win, draw) of the matches after each block and of the block itself
  forecasts <- function(s) {
    m <- matches[[s]]; bl <- sort(unique(m$block)); before <- odds[odds$season == SEASONS[match(s, SEASONS) - 1], ]; now <- odds[odds$season == s, ]
    now_1x2 <- mutate(now, su = NA); later <- own <- coef <- list(); th <- START                       # the live odds of the next round include 1-X-2 only
    for (b in bl) {
      ref <- min(m$date[m$block == b]); d <- rbind(before, now[now$block < b, ], now_1x2[now_1x2$block == b, ])
      th[3] <- max(-0.5, min(0.5, th[3]))                                                              # rho may be saturated, where its gradient vanishes
      th <- fit_elo(d, exp(-XI * pmax(0, as.numeric(ref - d$date))), th); x <- xs[[s]][[as.character(b)]]
      q <- list(mu = th[1], h = th[2], rho = 0.2 * tanh(th[3]), a = th[4] * x, d = th[5] * x)
      pr <- function(k) { if (!length(k)) return(matrix(NA_real_, 0, 2)); p <- predict_matches(q, m[k, ]); cbind(p$p1, p$px) }
      later[[b]] <- pr(which(m$block > b)); own[[b]] <- pr(which(m$block == b)); coef[[b]] <- c(b, th)
    }
    list(later = do.call(rbind, later), own = do.call(rbind, own), coef = do.call(rbind, coef))
  }
  f <- map(set_names(SEASONS[-1]), forecasts)                                                          # the first season has no previous odds
  logit <- map(set_names(SEASONS[-1]), function(s) { ix <- z$index[[s]]$later; m <- matches[[s]]; at <- function(k) map2_dbl(as.character(ix$b), k[ix$row], ~ xs[[s]][[.x]][.y])
    logit_probs(fit_logit(odds[odds$season < s, ]), at(m$i) - at(m$j))[, 1:2] })
  saveRDS(list(pred = list(own = map(f, ~ .x[c("later", "own")]), logit = logit), coef = map(f, "coef")), work_file("elo", division))
  message(DIVISIONS[[division]]$name, ": Elo model ready")
}
